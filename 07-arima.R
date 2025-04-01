library(argo)

source("D:/covid/data/analyse/code/01_data_prepare.R")

covid_warning <- read.csv("D:/covid/data/warning_covid.csv",header = T, fileEncoding = "UTF-8")
covidsy_warning <- read.csv("D:/covid/data/warning_covidsy.csv",header = T, fileEncoding = "UTF-8")
covid_warning <- covid_warning[!is.na(covid_warning$false1),]
covidsy_warning <- covidsy_warning[!is.na(covidsy_warning$false1),]
city_code <- data.frame(covid_warning$CODE)

base <- read.csv("D:/covid/data/各城市基础信息.csv",fileEncoding = "UTF-8-BOM",header = T)
head(base)
med <- read.csv("D:/covid/data/中国城市医疗资源2020年.csv",fileEncoding = "UTF-8-BOM",header = T)
medical <- med[,-2]
colnames(medical) <- c("城市","hos","doc","perhos","perdoc","hosall")
base <- full_join(base, medical, by = c("城市"="城市"))
city_base <- base[,c(1,7:19,24:29,39:42)]
data <- full_join(data,base[,c(1,5)],by = c("CODE"="CODE"))
data <- data[!is.na(data$date),]

arns_model <- function (data, exogen, C_lag = 1:7, C_training = 14, 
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
      
      if (length(zero_indices) > 5 & length(nonzero_indices) > 5) {
        nqxmat <- plnorm(xmat,meanlog = log(nfitmean),sdlog = nfitsd)
        sqxmat <- plnorm(xmat,meanlog = log(sfitmean),sdlog = sfitsd)
        xmat[which((nqxmat+sqxmat-1)<0)] <- 0
      } else {
        nqxmat <- abs(xmat-nfitmean)
        sqxmat <- abs(xmat-sfitmean)
        xmat[which(nqxmat<=sqxmat)] <- 0
      }
      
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

accuracy.table <- data.frame(matrix(ncol = 3, nrow = 0))

for (i in 1:nrow(city_code)) {
  print(i)
  
  code <- city_code$covid_warning.CODE[i]
  temp <- data[data$CODE == code,]
  temp$date <- as.Date(temp$date)
  temp$inc <- (temp$cases/temp$Popu_million)/10
  temp_cases <- xts(temp$inc, order.by = temp$date)
  temp_covid <- xts(temp$covid, order.by = temp$date)
  temp_cases[is.na(temp_cases)] <- 0
  temp_covid[is.na(temp_covid)] <- 0
  
  model <- arns_model(data = temp_cases, exogen = NULL, C_training = 30, C_lag = 1:28)
  
  origin.table <- as.data.frame(temp_cases)
  predict.table <- as.data.frame(model$pred)
  table <- cbind(origin.table,predict.table)
  colnames(table) <- c("cases","predict")
  table$date <- rownames(table)
  table$date <- as.Date(table$date)
  table$predict[table$predict <= 0] <- 0
  
  write.csv(table, file = paste("D:/covid/data/figs/model/ar/incidence/covid/lag 28 -30/predict_",code,"_covid.csv"), row.names = FALSE)
  
  ggplot() +
    geom_line(table,mapping = aes(x = date, y = cases, group = 1), color = "darkblue") +
    geom_line(table, 
              mapping = aes(x = date, y = predict, group = 1), color = "darkred") +
    labs(x = "Date", y = "Daily cases & Predictions") + ylim(0,max(table$cases)) +
    mytheme
  ggsave(filename = paste("D:/covid/data/figs/model/ar/incidence/covid/lag 28 -30/figs/Fig ar_predict_",code,"_covid.png"),width = 12, height = 6, dpi = 300)
  
  table_2023 <- table[table$date > as.Date('2021-12-31'),]
  inverse_n <- 1/nrow(table_2023)
  
  accuracy.table[i,1] <- code
  accuracy.table[i,2] <- sqrt(inverse_n * sum(((table_2023[, 2] - (table_2023[, 1])^2))))
  accuracy.table[i,3] <- inverse_n * sum(abs((table_2023[, 2]) - (table_2023[, 1])))
  accuracy.table[i,4] <- 1 - sum(((table_2023[, 2]) - (table_2023[, 1])) * ((table_2023[, 2]) - (table_2023[, 1]))) / sum(((table_2023[, 1]) - mean((table_2023[, 1]))) * ((table_2023[, 1]) - mean((table_2023[, 1]))))
  
}

colnames(accuracy.table) <- c("CODE","RMSE","MAE","Rsq")
write.csv(accuracy.table, file = "D:/covid/data/figs/model/ar/incidence/covid/lag 28 -30/accuracy_table.csv", row.names = FALSE)
