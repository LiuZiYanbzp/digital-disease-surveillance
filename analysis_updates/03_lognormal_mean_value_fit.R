library(propagate) 
library(investr)

source("D:/covid/data/analyse/code/01_data_prepare.R")

##city level variant distribution####################################################################################################
df <- list()
for (i in seq_len(ncity)) {
  data_n <- data[which(data$city_index == i), ]
  if (sum(data_n$cases > 0, na.rm = TRUE) < 5) {
    data_n <- data_n[FALSE, ]
    df[[i]] <- data_n
  } else {
    data_n$date <- as.Date(data_n$date)
    data_n <- data_n %>% arrange(date)
    min_consecutive_count <- 3
    consecutive_count <- 0
    selected <- rep(FALSE, nrow(data_n))
    for (j in seq_len(nrow(data_n))) {
      if (j > 1) {
        if (is.na(data_n$date[j]) || is.na(data_n$date[j - 1]) ||
            as.integer(data_n$date[j] - data_n$date[j - 1]) != 1) {
          consecutive_count <- 0
        }
      }
      if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] == 0) {
        consecutive_count <- consecutive_count + 1
      } else {
        consecutive_count <- 0
      }
      if (consecutive_count >= min_consecutive_count) {
        selected[(j - min_consecutive_count + 1):j] <- TRUE
      }
    }
    result_df <- data_n[selected, ]
    #result_df$covid[result_df$covid==0] <- NA
    #result_df$covidsy[result_df$covidsy==0] <- NA
    df[[i]] <- result_df
  }
  print(i)
}
citynoise <- df

df <- list()
for (i in seq_len(ncity)) {
  data_n <- data[which(data$city_index == i), ]
  if (sum(data_n$cases > 0, na.rm = TRUE) < 5) {
    data_n <- data_n[FALSE, ]
    df[[i]] <- data_n
  } else {
    data_n$date <- as.Date(data_n$date)
    data_n <- data_n %>% arrange(date)
    min_consecutive_count <- 3
    consecutive_count <- 0
    selected <- rep(FALSE, nrow(data_n))
    for (j in seq_len(nrow(data_n))) {
      if (j > 1) {
        if (is.na(data_n$date[j]) || is.na(data_n$date[j - 1]) ||
            as.integer(data_n$date[j] - data_n$date[j - 1]) != 1) {
          consecutive_count <- 0
        }
      }
      if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] > 0) {
        consecutive_count <- consecutive_count + 1
      } else {
        consecutive_count <- 0
      }
      if (consecutive_count >= min_consecutive_count) {
        selected[(j - min_consecutive_count + 1):j] <- TRUE
      }
    }
    result_df <- data_n[selected, ]
    #result_df$covid[result_df$covid==0] <- NA
    #result_df$covidsy[result_df$covidsy==0] <- NA
    df[[i]] <- result_df
  }
  print(i)
}
cityoutbreak <- df


df.empty1 <- data.frame(matrix(ncol = 7, nrow = 0))
for (i in 1:ncity) {
  temp <- citynoise[[i]]
  df.empty <- data.frame(matrix(ncol = 7, nrow = 0))
  covid <- as.numeric(na.omit(temp$covid))
  covid <- covid[covid>0]
  covidsy <- as.numeric(na.omit(temp$covidsy))
  covidsy <- covidsy[covidsy>0]
  if (length(covid) >= 15) {
    fit1 <- fitdist(covid, "lnorm")
    df.empty[i,1] <- fit1$estimate[1]
    df.empty[i,2] <- fit1$estimate[2]
    df.empty[i,3] <- kurtosis(covid)
  } else {
    df.empty[i,1] <- NA
    df.empty[i,2] <- NA
    df.empty[i,3] <- NA
  }
  if (length(covidsy) >= 15) {
    fit2 <- fitdist(covidsy, "lnorm")
    df.empty[i,4] <- fit2$estimate[1]
    df.empty[i,5] <- fit2$estimate[2]
    df.empty[i,6] <- kurtosis(covidsy)
  } else {
    df.empty[i,4] <- NA
    df.empty[i,5] <- NA
    df.empty[i,6] <- NA
  }
  if (nrow(temp) == 0) {
    df.empty[i,7] <- NA
  } else {
    df.empty[i,7] <- temp$CODE[1]
  }
  df.empty <- df.empty[!is.na(df.empty$X1)&!is.na(df.empty$X2)&!is.na(df.empty$X3)&!is.na(df.empty$X4),]
  df.empty1 <- rbind(df.empty1,df.empty)
  print(i)
}
var_citynoise <- df.empty1


df.empty1 <- data.frame(matrix(ncol = 7, nrow = 0))
for (i in 1:ncity) {
  temp <- cityoutbreak[[i]]
  df.empty <- data.frame(matrix(ncol = 7, nrow = 0))
  covid <- as.numeric(na.omit(temp$covid))
  covid <- covid[covid>0]
  covidsy <- as.numeric(na.omit(temp$covidsy))
  covidsy <- covidsy[covidsy>0]
  if (length(covid) >= 15) {
    fit1 <- fitdist(covid, "lnorm")
    df.empty[i,1] <- fit1$estimate[1]
    df.empty[i,2] <- fit1$estimate[2]
    df.empty[i,3] <- kurtosis(covid)
  } else {
    df.empty[i,1] <- NA
    df.empty[i,2] <- NA
    df.empty[i,3] <- NA
  }
  if (length(covidsy) >= 15) {
    fit2 <- fitdist(covidsy, "lnorm")
    df.empty[i,4] <- fit2$estimate[1]
    df.empty[i,5] <- fit2$estimate[2]
    df.empty[i,6] <- kurtosis(covidsy)
  } else {
    df.empty[i,4] <- NA
    df.empty[i,5] <- NA
    df.empty[i,6] <- NA
  }
  if (nrow(temp) == 0) {
    df.empty[i,7] <- NA
  } else {
    df.empty[i,7] <- temp$CODE[1]
  }
  df.empty <- df.empty[!is.na(df.empty$X1)&!is.na(df.empty$X2)&!is.na(df.empty$X3)&!is.na(df.empty$X4),]
  df.empty1 <- rbind(df.empty1,df.empty)
  print(i)
}
var_cityoutbreak <- df.empty1

colnames(var_citynoise) <- c("mean_covid","sd_covid","kurtosis_covid",
                             "mean_covidsy","sd_covidsy","kurtosis_covidsy","CODE") 
colnames(var_cityoutbreak) <- c("mean_covid","sd_covid","kurtosis_covid",
                                "mean_covidsy","sd_covidsy","kurtosis_covidsy","CODE") 

write.csv(var_citynoise, file = "D:/covid/data/noise_mean_kurtosis.csv", row.names = FALSE)
write.csv(var_cityoutbreak, file = "D:/covid/data/signal_mean_kurtosis.csv", row.names = FALSE)

base <- read.csv("D:/covid/data/各城市基础信息.csv",fileEncoding = "UTF-8-BOM",header = T)
head(base)
med <- read.csv("D:/covid/data/中国城市医疗资源2020年.csv",fileEncoding = "UTF-8-BOM",header = T)
medical <- med[,-2]
colnames(medical) <- c("城市","hos","doc","perhos","perdoc","hosall")
base <- full_join(base, medical, by = c("城市"="城市"))
city_base <- base[,c(1,7:19,24:29,39:42)]
##1noise fit############################################################################################
var_citynoise <- full_join(var_citynoise,sei_values,by = c("CODE"="CODE"))
var_citynoise$mu_covid <- exp(var_citynoise$mean_covid+0.5*(var_citynoise$sd_covid)*(var_citynoise$sd_covid))
var_citynoise$mu_covidsy <- exp(var_citynoise$mean_covidsy+0.5*(var_citynoise$sd_covidsy)*(var_citynoise$sd_covidsy))

var_citynoise_1 <- var_citynoise[!is.na(var_citynoise$mu_covid),]
var_citynoise_1$sei <- (var_citynoise_1$sei - min(var_citynoise_1$sei)) / (max(var_citynoise_1$sei) - min(var_citynoise_1$sei))
var_citynoise_1 <- var_citynoise_1[!is.na(var_citynoise_1$mean_covid),]

df.density <- data.frame(matrix(ncol = 4, nrow = 0))
df.density1 <- df.density
for (i in 1:nrow(var_citynoise_1)) {
  print(i)
  mean <- var_citynoise_1$mean_covid[i]
  sd <- var_citynoise_1$sd_covid[i]
  max <- qlnorm(0.9999,mean,sd)
  min <- qlnorm(0.0001,mean,sd)
  x <- seq(min, max, length.out = 1000)
  y <- dlnorm(x, mean, sd)
  df.density1[1:1000,1] <- x
  df.density1[1:1000,2] <- y
  df.density1[1:1000,3] <- var_citynoise_1$CODE[i]
  df.density1[1:1000,4] <- var_citynoise_1$sei[i]
  df.density <- rbind(df.density,df.density1)
}
covid_noise_density <- df.density
colnames(covid_noise_density) <- c("probility","density","CODE","sei")

pdf("D:/covid/data/figs/update/Fig noise baiduindex search lognormal.pdf", width=6, height=6)
ggplot(covid_noise_density) +
  geom_line(aes(x = probility, y = density, group = sei, color = sei), linewidth = 0.71) +
  scale_color_gradient(low = "#8e2ff0", high = "#f9d707") +
  scale_x_continuous(limits = c(0,450), breaks = seq(0,450,50)) +
  labs(x = "Baidu index search volume (per million)", y = "Probability ") +
  mytheme 
dev.off()


model <- gam(log(mu_covid)~log(sei+0.1),data = var_citynoise_1)
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_n <- predict

pdf("D:/covid/data/figs/update/Fig covid_noise value by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = mu_covid), 
             size = 2.5, color = "#f0c9cd") +
  geom_line(predict_n, mapping = aes(x = x_pred, y = exp(y_mean)),
            color = "#cb3e4d", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_n, mapping = aes(x = x_pred, y = exp(y_mean), ymin = exp(y_low), ymax = exp(y_high)),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#cb3e4d", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = paste("Baidu index search average volume","\n","(per million)")) +
  scale_y_continuous(limits = c(0,350), breaks = seq(0,350,50)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid_noise sd by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = sd_covid), 
             size = 2.5, color = "#f0c9cd") +
  labs(x = "socio-economic index (SEI)", y = "Baidu index Standard Deviation") +
  #scale_y_continuous(limits = c(0,4), breaks = seq(0,4,0.5)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

##1outbreak fit############################################################################################
var_cityoutbreak <- full_join(var_cityoutbreak,sei_values,by = c("CODE"="CODE"))
var_cityoutbreak$mu_covid <- exp(var_cityoutbreak$mean_covid+0.5*(var_cityoutbreak$sd_covid)*(var_cityoutbreak$sd_covid))
var_cityoutbreak$mu_covidsy <- exp(var_cityoutbreak$mean_covidsy+0.5*(var_cityoutbreak$sd_covidsy)*(var_cityoutbreak$sd_covidsy))

var_cityoutbreak_1 <- var_cityoutbreak[!is.na(var_cityoutbreak$mu_covid),]
var_cityoutbreak_1$sei <- (var_cityoutbreak_1$sei - min(var_cityoutbreak_1$sei)) / (max(var_cityoutbreak_1$sei) - min(var_cityoutbreak_1$sei))
var_cityoutbreak_1 <- var_cityoutbreak_1[!is.na(var_cityoutbreak_1$mean_covid),]


df.density <- data.frame(matrix(ncol = 4, nrow = 0))
df.density1 <- df.density
for (i in 1:nrow(var_cityoutbreak_1)) {
  print(i)
  mean <- var_cityoutbreak_1$mean_covid[i]
  sd <- var_cityoutbreak_1$sd_covid[i]
  max <- qlnorm(0.9999,mean,sd)
  min <- qlnorm(0.0001,mean,sd)
  x <- seq(min, max, length.out = 1000)
  y <- dlnorm(x, mean, sd)
  df.density1[1:1000,1] <- x
  df.density1[1:1000,2] <- y
  df.density1[1:1000,3] <- var_cityoutbreak_1$CODE[i]
  df.density1[1:1000,4] <- var_cityoutbreak_1$sei[i]
  df.density <- rbind(df.density,df.density1)
}
covid_outbreak_density <- df.density
colnames(covid_outbreak_density) <- c("probility","density","CODE","sei")

pdf("D:/covid/data/figs/update/Fig outbreak baiduindex search lognormal.pdf", width=6, height=6)
ggplot(covid_outbreak_density) +
  geom_line(aes(x = probility, y = density, group = sei, color = sei), linewidth = 0.71) +
  scale_color_gradient(low = "#8e2ff0", high = "#f9d707") +
  scale_x_continuous(limits = c(0,600), breaks = seq(0,600,100)) +
  labs(x = "Baidu index search volume (per million)", y = "Probability ") +
  mytheme 
dev.off()


model <- gam(log(mu_covid)~log(sei+0.1),data = var_cityoutbreak_1)
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_o <- predict

pdf("D:/covid/data/figs/update/Fig covid_outbreak value by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = mu_covid), 
             size = 2.5, color = "#b8d5e8") +
  geom_line(predict_o, mapping = aes(x = x_pred, y = exp(y_mean)),
            color = "#2c6488", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_o, mapping = aes(x = x_pred, y = exp(y_mean), ymin = exp(y_low), ymax = exp(y_high)),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#2c6488", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = paste("Baidu index search average volume","\n","(per million)")) +
  scale_y_continuous(limits = c(0,500), breaks = seq(0,500,50)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid_outbreak sd by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = sd_covid), 
             size = 2.5, color = "#b8d5e8") +
  labs(x = "socio-economic index (SEI)", y = "Baidu index Standard Deviation") +
  #scale_y_continuous(limits = c(0,4), breaks = seq(0,4,0.5)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()


##2noise fit############################################################################################
model <- gam(log(mu_covidsy)~log(sei+0.1),data = var_citynoise_1)
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_n <- predict

pdf("D:/covid/data/figs/update/Fig covidsy_noise value by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = mu_covidsy), 
             size = 2.5, color = "#f0c9cd") +
  geom_line(predict_n, mapping = aes(x = x_pred, y = exp(y_mean)),
            color = "#cb3e4d", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_n, mapping = aes(x = x_pred, y = exp(y_mean), ymin = exp(y_low), ymax = exp(y_high)),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#cb3e4d", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = paste("Baidu index search average volume","\n","(per million)")) +
  scale_y_continuous(limits = c(0,350), breaks = seq(0,350,50)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covidsy_noise sd by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = sd_covidsy), 
             size = 2.5, color = "#f0c9cd") +
  labs(x = "socio-economic index (SEI)", y = "Baidu index Standard Deviation") +
  #scale_y_continuous(limits = c(0,4), breaks = seq(0,4,0.5)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

##2outbreak fit############################################################################################
model <- gam(log(mu_covidsy)~log(sei+0.1),data = var_cityoutbreak_1)
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_o <- predict

pdf("D:/covid/data/figs/update/Fig covidsy_outbreak value by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = mu_covidsy), 
             size = 2.5, color = "#b8d5e8") +
  geom_line(predict_o, mapping = aes(x = x_pred, y = exp(y_mean)),
            color = "#2c6488", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_o, mapping = aes(x = x_pred, y = exp(y_mean), ymin = exp(y_low), ymax = exp(y_high)),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#2c6488", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = paste("Baidu index search average volume","\n","(per million)")) +
  scale_y_continuous(limits = c(0,500), breaks = seq(0,500,50)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covidsy_outbreak sd by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = sd_covidsy), 
             size = 2.5, color = "#b8d5e8") +
  labs(x = "socio-economic index (SEI)", y = "Baidu index Standard Deviation") +
  #scale_y_continuous(limits = c(0,4), breaks = seq(0,4,0.5)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

##mean-sd#######################################################################################

pdf("D:/covid/data/figs/update/covid_noise mean-sd.pdf", width=6, height=6)
ggplot(var_citynoise_1[var_citynoise_1$mu_covid<600,],aes(x = exp(mean_covid),
                         y = sd_covid)) +
  geom_point(color = "#cb3e4d", alpha = 0.6, size = 3) +
  geom_smooth(method = "glm", color = "#cb3e4d", alpha = 0.3) +
  #scale_x_continuous(limits = c(0,3), breaks = seq(0,3,2)) +
  #scale_y_continuous(limits = c(0.18,0.5), breaks = seq(0.2,0.6,0.1)) +
  labs(x = paste("Baidu index search average volume","\n","(per million)"), y = "Standard Deviation") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/covidsy_noise mean-sd.pdf", width=6, height=6)
ggplot(var_citynoise_1[var_citynoise_1$mu_covid<600,],aes(x = exp(mean_covidsy),
                         y = sd_covidsy)) +
  geom_point(color = "#cb3e4d", alpha = 0.6, size = 3) +
  geom_smooth(method = "gam", color = "#cb3e4d", alpha = 0.3) +
  #scale_y_continuous(limits = c(0,0.5), breaks = seq(0,0.5,0.1)) +
  labs(x = paste("Baidu index search average volume","\n","(per million)"), y = "Standard Deviation") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/covid_outbreak mean-sd.pdf", width=6, height=6)
ggplot(var_cityoutbreak_1,aes(x = mean_covid,
                            y = sd_covid)) +
  geom_point(color = "#cb3e4d", alpha = 0.6, size = 3) +
  geom_smooth(method = "glm", color = "#cb3e4d", alpha = 0.3) +
  #scale_y_continuous(limits = c(0.1,0.6), breaks = seq(0.1,0.6,0.1)) +
  labs(x = paste("Baidu index search average volume","\n","(per million)"), y = "Standard Deviation") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/covidsy_outbreak mean-sd.pdf", width=6, height=6)
ggplot(var_cityoutbreak_1,aes(x = mean_covidsy,
                            y = sd_covidsy)) +
  geom_point(color = "#cb3e4d", alpha = 0.6, size = 3) +
  geom_smooth(method = "glm", color = "#cb3e4d", alpha = 0.3) +
  #scale_y_continuous(limits = c(0.1,0.6), breaks = seq(0.1,0.6,0.1)) +
  labs(x = paste("Baidu index search average volume","\n","(per million)"), y = "Standard Deviation") +
  mytheme
dev.off()

##kur#######################################################################################
model <- gam(log(kurtosis_covid)~sei,data = var_citynoise_1)
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_n <- predict

pdf("D:/covid/data/figs/update/Fig covid_noise kurtosis by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = kurtosis_covid), 
             size = 2.5, color = "#f0c9cd") +
  geom_line(predict_n, mapping = aes(x = x_pred, y = exp(y_mean)),
            color = "#cb3e4d", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_n, mapping = aes(x = x_pred, y = exp(y_mean), ymin = exp(y_low), ymax = exp(y_high)),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#cb3e4d", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Baidu index search kurtosis") +
  scale_y_continuous(limits = c(-2.5,15), breaks = seq(-2.5,15,2.5)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

model <- gam(log(kurtosis_covid+2)~sei,data = var_cityoutbreak_1[var_cityoutbreak_1$kurtosis_covid<6,])
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_o <- predict

pdf("D:/covid/data/figs/update/Fig covid_outbreak kurtosis by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = kurtosis_covid), 
             size = 2.5, color = "#b8d5e8") +
  geom_line(predict_o, mapping = aes(x = x_pred, y = exp(y_mean)-2),
            color = "#2c6488", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_o, mapping = aes(x = x_pred, y = exp(y_mean)-2, ymin = exp(y_low)-2, ymax = exp(y_high)-2),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#2c6488", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Baidu index search kurtosis") +
  scale_y_continuous(limits = c(-2,6), breaks = seq(-2,6,2)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

model <- gam(log(kurtosis_covidsy)~sei,data = var_citynoise_1[var_citynoise_1$kurtosis_covidsy<25,])
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_n <- predict

pdf("D:/covid/data/figs/update/Fig covidsy_noise kurtosis by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = kurtosis_covidsy), 
             size = 2.5, color = "#f0c9cd") +
  geom_line(predict_n, mapping = aes(x = x_pred, y = exp(y_mean)),
            color = "#cb3e4d", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_n, mapping = aes(x = x_pred, y = exp(y_mean), ymin = exp(y_low), ymax = exp(y_high)),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#cb3e4d", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Baidu index search kurtosis") +
  scale_y_continuous(limits = c(-2.5,15), breaks = seq(-2.5,15,2.5)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

model <- gam(log(kurtosis_covidsy+2)~sei,data = var_cityoutbreak_1[var_cityoutbreak_1$kurtosis_covidsy<6,])
summary(model)
plot(residuals.gam(model))

set.seed(123)
newd <- data.frame(sei=runif(1000, min = 0, max = 1))

d1 <- predict.gam(model, newd, se.fit = TRUE)
predict <- data.frame(newd$sei,
                      d1$fit,
                      d1$se.fit) 
colnames(predict) <- c("x_pred","y_mean","y_sd")
predict$y_low <- predict$y_mean-2*predict$y_sd
predict$y_high <- predict$y_mean+2*predict$y_sd
head(predict)
predict_o <- predict

pdf("D:/covid/data/figs/update/Fig covidsy_outbreak kurtosis by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = kurtosis_covidsy), 
             size = 2.5, color = "#b8d5e8") +
  geom_line(predict_o, mapping = aes(x = x_pred, y = exp(y_mean)-2),
            color = "#2c6488", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_o, mapping = aes(x = x_pred, y = exp(y_mean)-2, ymin = exp(y_low)-2, ymax = exp(y_high)-2),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#2c6488", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Baidu index search kurtosis") +
  scale_y_continuous(limits = c(-2,6), breaks = seq(-2,6,2)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()

################################################################################################
# load shape file for Brazil
map <- read_sf("D:/covid/data/shp/市.shp")
# dim(map)

# Create adjacency matrix
sf_use_s2(FALSE)
nb.map <- poly2nb(as_Spatial(map$geometry))
g.file <- "D:/covid/data/figs/map.graph"
if (!file.exists(g.file)) nb2INLA(g.file, nb.map)

noise_map <- var_citynoise %>%
  dplyr::select(CODE, sd_covid_noise = sd_covid, sd_covidsy_noise = sd_covidsy,
                mu_covid_noise = mu_covid, mu_covidsy_noise = mu_covidsy)
signal_map <- var_cityoutbreak %>%
  dplyr::select(CODE, sd_covid_signal = sd_covid, sd_covidsy_signal = sd_covidsy,
                mu_covid_signal = mu_covid, mu_covidsy_signal = mu_covidsy)
map$市代码 <- as.character(map$市代码)
noise_map$CODE <- as.character(noise_map$CODE)
signal_map$CODE <- as.character(signal_map$CODE)
lognormal_map <- left_join(map, noise_map, by = c("市代码" = "CODE"))
lognormal_map <- left_join(lognormal_map, signal_map, by = c("市代码" = "CODE"))
mask_covid <- which(lognormal_map$mu_covid_noise > 6)
mask_covidsy <- which(lognormal_map$mu_covidsy_noise > 6)
lognormal_map$mu_covid_noise[mask_covid] <- NA
lognormal_map$mu_covidsy_noise[mask_covidsy] <- NA
lognormal_map$sd_covid_noise[mask_covid] <- NA
lognormal_map$sd_covidsy_noise[mask_covidsy] <- NA

pdf("D:/covid/data/figs/update/Fig covid_mu_noise_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = mu_covid_noise), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#cb3e4d", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()

pdf("D:/covid/data/figs/update/Fig covidsy_mu_noise_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = mu_covidsy_noise), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#cb3e4d", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()

pdf("D:/covid/data/figs/update/Fig covid_sd_noise_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = sd_covid_noise), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#cb3e4d", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()

pdf("D:/covid/data/figs/update/Fig covidsy_sd_noise_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = sd_covidsy_noise), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#cb3e4d", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()

pdf("D:/covid/data/figs/update/Fig covid_mu_signal_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = mu_covid_signal), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#2c6488", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()

pdf("D:/covid/data/figs/update/Fig covidsy_mu_signal_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = mu_covidsy_signal), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#2c6488", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()

pdf("D:/covid/data/figs/update/Fig covid_sd_signal_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = sd_covid_signal), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#2c6488", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()

pdf("D:/covid/data/figs/update/Fig covidsy_sd_signal_pheatmap.pdf", width=6, height=6)
ggplot(lognormal_map) + 
  geom_sf(aes(fill = sd_covidsy_signal), alpha = 0.8, lwd = 0) +
  scale_fill_gradient(low = "#ffffff", high = "#2c6488", na.value = "#f3f2f2") +
  labs(fill = "Baidu index search volume") + 
  theme_void()
dev.off()