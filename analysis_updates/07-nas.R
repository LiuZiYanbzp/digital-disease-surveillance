source("D:/covid/data/analyse/code/01_data_prepare.R")

base <- read.csv("D:/covid/data/各城市基础信息.csv",fileEncoding = "UTF-8-BOM",header = T)
head(base)
med <- read.csv("D:/covid/data/中国城市医疗资源2020年.csv",fileEncoding = "UTF-8-BOM",header = T)
medical <- med[,-2]
colnames(medical) <- c("城市","hos","doc","perhos","perdoc","hosall")
base <- full_join(base, medical, by = c("城市"="城市"))
city_base <- base[,c(1,7:19,24:29,39:42)]
data <- full_join(data,base[,c(1,5)],by = c("CODE"="CODE"))
data <- data[!is.na(data$date),]

city_code <- data.frame(CODE = sort(unique(data$CODE[!is.na(data$CODE) & nzchar(trimws(as.character(data$CODE)))])))

C_lag <- 1:21
C_training <- 30L
N_training <- 360L
C_noise_signal <- 3L
alpha_noise <- 0.05
alpha_signal <- 0.05
evaluation_start_date <- as.Date("2021-03-01")
evaluation_end_date <- as.Date("2022-09-30")
output_dir <- "D:/covid/data/figs/model/nslag/incidence/covid/cutoff05/lag 21 -30"
figure_dir <- file.path(output_dir,"figs")
dir.create(output_dir,recursive = TRUE,showWarnings = FALSE)
dir.create(figure_dir,recursive = TRUE,showWarnings = FALSE)

get_noise_signal <- function(cases, D) {
  status <- rep("Excluded",length(cases))
  status[is.finite(cases) & cases == 0] <- "Noise"
  status[is.finite(cases) & cases > 0] <- "Signal"
  rr <- rle(status)
  len <- rep(rr$lengths,rr$lengths)
  list(noise = which(status == "Noise" & len >= D),
       signal = which(status == "Signal" & len >= D))
}

threshold_component <- function(x, p) {
  x <- x[is.finite(x)]
  pos <- x[x > 0]
  n <- length(x)
  np <- length(pos)
  raw_mean <- if (n) mean(x) else NA_real_
  raw_sd <- if (n >= 2L) sd(x) else NA_real_

  if (n >= 6L && np >= 2L && is.finite(sd(pos)) && sd(pos) > 0) {
    lx <- log(pos)
    mu <- mean(lx)
    sig <- sqrt(mean((lx - mu)^2))
    if (is.finite(sig) && sig > 0) {
      q <- qlnorm(p,meanlog = mu,sdlog = sig)
      if (is.finite(q)) return(q)
    }
  }
  if (n < 2L || !is.finite(raw_mean) || !is.finite(raw_sd) || raw_mean < 0) {
    return(NA_real_)
  }
  if (raw_mean == 0 && raw_sd == 0) return(0)
  if (raw_mean <= 0) return(NA_real_)

  # Retain the legacy raw-SD fallback used in the supplementary sensitivity analysis.
  q <- suppressWarnings(qlnorm(p,meanlog = log(raw_mean),sdlog = raw_sd))
  if (is.finite(q) && q >= 0) q else NA_real_
}

get_nas_cutoff <- function(cases, search, D = 3L,
                           alpha_noise = 0.05, alpha_signal = 0.05) {
  ids <- get_noise_signal(cases,D)
  q_noise <- threshold_component(search[ids$noise],1 - alpha_noise)
  q_signal <- threshold_component(search[ids$signal],alpha_signal)
  q <- c(q_noise,q_signal)
  q <- q[is.finite(q)]
  if (length(q)) min(q) else NA_real_
}

predict_supports_rankdeficient <- "rankdeficient" %in% names(formals(getS3method("predict","lm")))

nslag_model <- function (data, exogen, C_lag = 1:21, C_training = 30, N_training = 360,
                         C_noise_signal = 3, alpha_noise = 0.05, alpha_signal = 0.05,
                         alpha = NA, use_all_previous = FALSE, mc.cores = 1, schedule = list()) {
  if (is.null(schedule$y_gap)) {
    schedule$y_gap <- 1
  }
  if (is.null(schedule$forecast)) {
    schedule$forecast <- 0
  }
  parm <- list(C_lag = C_lag, C_training = C_training, N_training = N_training,
               C_noise_signal = C_noise_signal, alpha_noise = alpha_noise,
               alpha_signal = alpha_signal, alpha = alpha,
               use_all_previous = use_all_previous, schedule = schedule)
  if (ncol(data) == 1) {
    data_mat <- matrix(rep(data, nrow(data)), nrow = nrow(data))
    colnames(data_mat) <- as.character(index(data))
    for (i in schedule$y_gap:min(ncol(data_mat), ncol(data_mat) - 1 + schedule$y_gap)) {
      data_mat[(i - schedule$y_gap + 1):nrow(data_mat), i] <- NA
    }
    data_mat <- xts::xts(data_mat, zoo::index(data))
  }
  if (ncol(exogen) == 1) {
    exogen_mat <- matrix(rep(exogen, nrow(exogen)), nrow = nrow(exogen))
    colnames(exogen_mat) <- as.character(index(exogen))
    for (i in schedule$y_gap:min(ncol(exogen_mat), ncol(exogen_mat) - 1 + schedule$y_gap)) {
      exogen_mat[(i - schedule$y_gap + 1):nrow(exogen_mat), i] <- NA
    }
    exogen_mat <- xts::xts(exogen_mat, zoo::index(exogen))
  }
  lasso.pred <- c()
  lasso.coef <- list()
  if (length(exogen) > 0) {
    if (!all(zoo::index(data) == zoo::index(exogen))) {
      stop("error in data and exogen: their time steps must match")
    }
  }
  if (N_training < C_noise_signal) stop("N_training must be at least C_noise_signal")
  starttime <- max(C_training + max(c(C_lag, 0)) + 2 * schedule$y_gap + schedule$forecast,
                   N_training + schedule$y_gap)
  endtime <- nrow(data)
  if (starttime > endtime) stop("Insufficient observations for the specified training and threshold-history windows")

  each_iteration <- function(i) {
    if (use_all_previous) {
      training_idx <- (schedule$y_gap + schedule$forecast + max(c(C_lag, 0))):(i - schedule$y_gap)
    } else {
      training_idx <- (i - C_training + 1):i - schedule$y_gap
    }

    # Use exactly the preceding N_training observations; the target day is excluded.
    history_end <- i - schedule$y_gap
    history_start <- max(1L,history_end - N_training + 1L)
    history_idx <- seq.int(history_start,history_end)
    history_cases <- as.numeric(data[history_idx])
    history_exogen <- as.numeric(exogen[history_idx])
    cutoff <- get_nas_cutoff(history_cases,history_exogen,C_noise_signal,
                             alpha_noise,alpha_signal)

    lagged_y <- sapply(C_lag, function(l) as.numeric(diag(data.matrix(exogen_mat[training_idx - l + 1 - schedule$y_gap - schedule$forecast, training_idx - schedule$forecast]))))
    if (length(lagged_y) == 0) {
      lagged_y <- NULL
    } else {
      colnames(lagged_y) <- paste0("lag_", C_lag + schedule$y_gap - 1)
    }

    design_matrix <- cbind(lagged_y)
    y.response <- data_mat[training_idx, i]

    if (max(y.response) == 0) {
      lasso.pred[i] <- 0
      lasso.coef[[i]] <- NA
    }

    lagged_y_next <- matrix(sapply(C_lag, function(l) as.numeric(exogen_mat[i - schedule$y_gap + 1 - l, i])), nrow = 1)
    if (length(lagged_y_next) == 0) {
      lagged_y_next <- NULL
    }
    newx <- lagged_y_next

    if (length(y.response[y.response > 0]) > 1) {
      newglm_indices <- which(y.response > 0)
      glmmodel <- lm(y.response[newglm_indices] ~ .,data = data.frame(design_matrix[newglm_indices,]))
      searchindex <- newx
      colnames(searchindex) <- colnames(design_matrix)
      previous_sqi <- as.numeric(exogen[i - schedule$y_gap])

      # An unavailable threshold follows the existing below-cutoff (intercept) branch.
      if (!is.finite(cutoff) || !is.finite(previous_sqi) || previous_sqi < cutoff) {
        lasso.pred[i] <- unname(glmmodel[["coefficients"]][["(Intercept)"]])
        lasso.coef[[i]] <- NA
      } else {
        if (predict_supports_rankdeficient) {
          prediction_cutoff <- predict(glmmodel,newdata = data.frame(searchindex),rankdeficient = "simple")
        } else {
          prediction_cutoff <- predict(glmmodel,newdata = data.frame(searchindex))
        }
        lasso.pred[i] <- prediction_cutoff[1]
        lasso.coef[[i]] <- glmmodel$coefficients
      }
    } else {
      lasso.pred[i] <- 0
      lasso.coef[[i]] <- NA
    }

    result_i <- list()
    result_i$pred <- lasso.pred[i]
    result_i$coef <- lasso.coef[[i]]
    result_i
  }
  result_all <- parallel::mclapply(starttime:endtime, each_iteration,
                                   mc.cores = mc.cores, mc.set.seed = FALSE)
  lasso.pred[starttime:endtime] <- sapply(result_all, function(x) x$pred)
  lasso.coef <- lapply(result_all, function(x) x$coef)
  data_mat$predict <- lasso.pred
  lasso.coef <- do.call("cbind", lasso.coef)
  colnames(lasso.coef) <- as.character(zoo::index(data_mat))[starttime:endtime]
  nslag <- list(pred = data_mat$predict, coef = lasso.coef, parm = parm)
  class(nslag) <- "nslag"
  nslag
}

calculate_accuracy <- function(table) {
  table_eval <- table[!is.na(table$date) & table$date > evaluation_start_date & table$date <= evaluation_end_date, , drop = FALSE]
  table_eval <- table_eval[is.finite(table_eval$cases) & is.finite(table_eval$predict), , drop = FALSE]
  n_eval <- nrow(table_eval)
  if (n_eval == 0L) {
    return(c(RMSE = NA_real_, MAE = NA_real_, Rsq = NA_real_))
  }
  error <- table_eval$predict - table_eval$cases
  rmse <- sqrt(mean(error^2))
  mae <- mean(abs(error))
  ss_total <- sum((table_eval$cases - mean(table_eval$cases))^2)
  rsq <- if (n_eval >= 2L && is.finite(ss_total) && ss_total > 0) {
    1 - sum(error^2) / ss_total
  } else {
    NA_real_
  }
  c(RMSE = rmse, MAE = mae, Rsq = rsq)
}

accuracy.table <- data.frame(CODE = character(), RMSE = numeric(), MAE = numeric(), Rsq = numeric(), stringsAsFactors = FALSE)

for (i in seq_len(nrow(city_code))) {
  print(i)

  code <- city_code$CODE[i]
  temp <- data[data$CODE == code,]
  temp$date <- as.Date(temp$date)
  temp$inc <- (temp$cases/temp$Popu_million)/10
  temp_cases <- xts(temp$inc, order.by = temp$date)
  temp_covid <- xts(temp$covid, order.by = temp$date)
  temp_cases[is.na(temp_cases)] <- 0
  temp_covid[is.na(temp_covid)] <- 0

  model <- nslag_model(data = temp_cases, exogen = temp_covid, C_lag = C_lag,
                       N_training = N_training, C_training = C_training,
                       C_noise_signal = C_noise_signal,
                       alpha_noise = alpha_noise, alpha_signal = alpha_signal)

  origin.table <- as.data.frame(temp_cases)
  predict.table <- as.data.frame(model$pred)
  table <- cbind(origin.table,predict.table)
  colnames(table) <- c("cases","predict")
  table$date <- rownames(table)
  table$date <- as.Date(table$date)
  table$predict[table$predict <= 0] <- 0

  write.csv(table, file = file.path(output_dir,paste("predict_",code,"_covid.csv")), row.names = FALSE)

  p <- ggplot() +
    geom_line(data = table,mapping = aes(x = date, y = cases, group = 1), color = "darkblue") +
    geom_line(data = table,
              mapping = aes(x = date, y = predict, group = 1), color = "darkred") +
    labs(x = "Date", y = "Daily cases & Predictions") + ylim(0,max(table$cases,na.rm = TRUE)) +
    mytheme
  ggsave(filename = file.path(figure_dir,paste("Fig ar_predict_",code,"_covid.png")),plot = p,width = 12, height = 6, dpi = 300)

  accuracy <- calculate_accuracy(table)
  accuracy.table[i,] <- list(as.character(code),accuracy["RMSE"],accuracy["MAE"],accuracy["Rsq"])

}

write.csv(accuracy.table, file = file.path(output_dir,"accuracy_table.csv"), row.names = FALSE)
