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
evaluation_start_date <- as.Date("2021-03-01")
evaluation_end_date <- as.Date("2022-09-30")
output_dir <- "D:/covid/data/figs/model/ar/incidence/covid/lag 21 -30"
figure_dir <- file.path(output_dir,"figs")
dir.create(output_dir,recursive = TRUE,showWarnings = FALSE)
dir.create(figure_dir,recursive = TRUE,showWarnings = FALSE)

arns_model <- function (data, exogen, C_lag = 1:21, C_training = 30,
                        alpha = NA, use_all_previous = FALSE, mc.cores = 1, schedule = list()) {
  if (is.null(schedule$y_gap)) {
    schedule$y_gap <- 1
  }
  if (is.null(schedule$forecast)) {
    schedule$forecast <- 0
  }
  parm <- list(C_lag = C_lag, C_training = C_training, alpha = alpha,
               use_all_previous = use_all_previous, schedule = schedule)
  if (ncol(data) == 1) {
    data_mat <- matrix(rep(data, nrow(data)), nrow = nrow(data))
    colnames(data_mat) <- as.character(index(data))
    for (i in schedule$y_gap:min(ncol(data_mat), ncol(data_mat) - 1 + schedule$y_gap)) {
      data_mat[(i - schedule$y_gap + 1):nrow(data_mat), i] <- NA
    }
    data_mat <- xts::xts(data_mat, zoo::index(data))
    data <- data_mat
  }
  lasso.pred <- c()
  lasso.coef <- list()
  if (length(exogen) > 0) {
    if (!all(zoo::index(data) == zoo::index(exogen))) {
      stop("error in data and exogen: their time steps must match")
    }
  }
  starttime <- C_training + max(c(C_lag, 0)) + 2 * schedule$y_gap + schedule$forecast
  endtime <- nrow(data)
  if (starttime > endtime) stop("Insufficient observations for the specified training and lag windows")

  each_iteration <- function(i) {
    if (use_all_previous) {
      training_idx <- (schedule$y_gap + schedule$forecast + max(c(C_lag, 0))):(i - schedule$y_gap)
    } else {
      training_idx <- (i - C_training + 1):i - schedule$y_gap
    }
    lagged_y <- sapply(C_lag, function(l) as.numeric(diag(data.matrix(data[training_idx - l + 1 - schedule$y_gap - schedule$forecast, training_idx - schedule$forecast]))))
    if (length(lagged_y) == 0) {
      lagged_y <- NULL
    } else {
      colnames(lagged_y) <- paste0("lag_", C_lag + schedule$y_gap - 1)
    }

    if (length(exogen) > 0 && schedule$y_gap > 0) {
      xmat <- lapply(1:schedule$y_gap, function(l) as.matrix(exogen[training_idx - schedule$forecast - l + 1, ]))
      xmat <- do.call(cbind, xmat)
      design_matrix <- cbind(lagged_y, xmat)
    } else {
      design_matrix <- cbind(lagged_y)
    }

    y.response <- data[training_idx, i]

    if (is.finite(alpha)) {
      lasso.fit <- glmnet::cv.glmnet(x = design_matrix,
                                     y = y.response, nfolds = 10, grouped = FALSE,
                                     alpha = alpha)
      lam.s <- lasso.fit$lambda.1se
    } else {
      lasso.fit <- lm(y.response ~ ., data = data.frame(design_matrix))
    }
    if (is.finite(alpha)) {
      lasso.coef[[i]] <- as.matrix(coef(lasso.fit, lambda = lam.s))
    } else {
      lasso.coef[[i]] <- as.matrix(coef(lasso.fit))
    }
    lagged_y_next <- matrix(sapply(C_lag, function(l) as.numeric(data[i - schedule$y_gap + 1 - l, i])), nrow = 1)
    if (length(lagged_y_next) == 0) {
      lagged_y_next <- NULL
    }
    if (length(exogen) > 0 && schedule$y_gap > 0) {
      xmat.new <- lapply(1:(schedule$y_gap), function(l) data.matrix(exogen[i - l + 1, ]))
      xmat.new <- do.call(cbind, xmat.new)
      newx <- cbind(lagged_y_next, xmat.new)
    } else {
      newx <- lagged_y_next
    }
    if (is.finite(alpha)) {
      predictions <- predict(lasso.fit, newx = newx, s = lam.s)
      lasso.pred[i] <- predictions[1]
    } else {
      colnames(newx) <- names(lasso.fit$coefficients)[-1]
      newx <- as.data.frame(newx)
      predictions <- predict(lasso.fit, newdata = newx)
      lasso.pred[i] <- predictions[1]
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
  data$predict <- lasso.pred
  lasso.coef <- do.call("cbind", lasso.coef)
  colnames(lasso.coef) <- as.character(zoo::index(data))[starttime:endtime]
  arns <- list(pred = data$predict, coef = lasso.coef, parm = parm)
  class(arns) <- "arns"
  arns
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

  model <- arns_model(data = temp_cases, exogen = NULL, C_training = C_training, C_lag = C_lag)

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
