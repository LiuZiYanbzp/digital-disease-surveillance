# Run 03_lognormal_mean_value_fit.R first in the same R session.
# This script uses the citynoise, cityoutbreak, ncity, sei_values and mytheme objects.
if (!all(vapply(c("citynoise", "cityoutbreak", "ncity", "sei_values", "mytheme"),
                exists, logical(1), inherits = TRUE))) {
  stop("Run 03_lognormal_mean_value_fit.R before this script, in the same R session.")
}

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
    max <- qlnorm(0.975,fit1$estimate[1],fit1$estimate[2])
    min <- qlnorm(0.025,fit1$estimate[1],fit1$estimate[2])
    
    p <- integrate(function(x) {
      y <- dlnorm(x,fit1$estimate[1],fit1$estimate[2])
      y * log(y)
    }, lower = min, upper = max)

    pdf_normal1 <- p$value
    df.empty[i,3] <- 1/(-pdf_normal1)
  } else {
    df.empty[i,1] <- NA
    df.empty[i,2] <- NA
    df.empty[i,3] <- NA
  }
  if (length(covidsy) >= 15) {
    fit2 <- fitdist(covidsy, "lnorm")
    df.empty[i,4] <- fit2$estimate[1]
    df.empty[i,5] <- fit2$estimate[2]
    max <- qlnorm(0.975,fit2$estimate[1],fit2$estimate[2])
    min <- qlnorm(0.025,fit2$estimate[1],fit2$estimate[2])
    
    p <- integrate(function(x) {
      y <- dlnorm(x,fit2$estimate[1],fit2$estimate[2])
      y * log(y)
    }, lower = min, upper = max)
    
    pdf_normal1 <- p$value
    df.empty[i,6] <- 1/(-pdf_normal1)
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
    max <- qlnorm(0.975,fit1$estimate[1],fit1$estimate[2])
    min <- qlnorm(0.025,fit1$estimate[1],fit1$estimate[2])
    
    p <- integrate(function(x) {
      y <- dlnorm(x,fit1$estimate[1],fit1$estimate[2])
      y * log(y)
    }, lower = min, upper = max)
    
    pdf_normal1 <- p$value
    df.empty[i,3] <- 1/(-pdf_normal1)
  } else {
    df.empty[i,1] <- NA
    df.empty[i,2] <- NA
    df.empty[i,3] <- NA
  }
  if (length(covidsy) >= 15) {
    fit2 <- fitdist(covidsy, "lnorm")
    df.empty[i,4] <- fit2$estimate[1]
    df.empty[i,5] <- fit2$estimate[2]
    max <- qlnorm(0.975,fit2$estimate[1],fit2$estimate[2])
    min <- qlnorm(0.025,fit2$estimate[1],fit2$estimate[2])
    
    p <- integrate(function(x) {
      y <- dlnorm(x,fit2$estimate[1],fit2$estimate[2])
      y * log(y)
    }, lower = min, upper = max)
    
    pdf_normal1 <- p$value
    df.empty[i,6] <- 1/(-pdf_normal1)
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

colnames(var_citynoise) <- c("mean_covid","sd_covid","inverse_shannon_index_covid",
                             "mean_covidsy","sd_covidsy","inverse_shannon_index_covidsy","CODE") 
colnames(var_cityoutbreak) <- c("mean_covid","sd_covid","inverse_shannon_index_covid",
                                "mean_covidsy","sd_covidsy","inverse_shannon_index_covidsy","CODE") 

write.csv(var_citynoise, file = "D:/covid/data/noise_mean_shannon.csv", row.names = FALSE)
write.csv(var_cityoutbreak, file = "D:/covid/data/signal_mean_shannon.csv", row.names = FALSE)

##1noise fit############################################################################################
var_citynoise <- full_join(var_citynoise,sei_values,by = c("CODE"="CODE"))
var_citynoise$mu_covid <- exp(var_citynoise$mean_covid+0.5*(var_citynoise$sd_covid)*(var_citynoise$sd_covid))
var_citynoise$mu_covidsy <- exp(var_citynoise$mean_covidsy+0.5*(var_citynoise$sd_covidsy)*(var_citynoise$sd_covidsy))

var_citynoise_1 <- var_citynoise[!is.na(var_citynoise$mu_covid),]
var_citynoise_1$sei <- (var_citynoise_1$sei - min(var_citynoise_1$sei)) / (max(var_citynoise_1$sei) - min(var_citynoise_1$sei))
var_citynoise_1 <- var_citynoise_1[!is.na(var_citynoise_1$mean_covid),]

model <- gam(inverse_shannon_index_covid~sei,data = var_citynoise_1)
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

pdf("D:/covid/data/figs/update/Fig inverse_shannon_index_covid_noise by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = inverse_shannon_index_covid), 
             size = 2.5, color = "#f0c9cd") +
  geom_line(predict_n, mapping = aes(x = x_pred, y = y_mean),
            color = "#cb3e4d", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_n, mapping = aes(x = x_pred, y = y_mean, ymin = y_low, ymax = y_high),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#cb3e4d", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Inverse shannon index") +
  scale_y_continuous(limits = c(0.15,0.3), breaks = seq(0.15,0.3,0.05)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()


model <- gam(inverse_shannon_index_covidsy~sei,data = var_citynoise_1)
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

pdf("D:/covid/data/figs/update/Fig inverse_shannon_index_covidsy_noise by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_citynoise_1, mapping = aes(x = sei, y = inverse_shannon_index_covidsy), 
             size = 2.5, color = "#f0c9cd") +
  geom_line(predict_n, mapping = aes(x = x_pred, y = y_mean),
            color = "#cb3e4d", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_n, mapping = aes(x = x_pred, y = y_mean, ymin = y_low, ymax = y_high),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#cb3e4d", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Inverse shannon index") +
  scale_y_continuous(limits = c(0.16,0.32), breaks = seq(0.16,0.32,0.04)) +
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


model <- gam(inverse_shannon_index_covid~sei,data = var_cityoutbreak_1)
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

pdf("D:/covid/data/figs/update/Fig inverse_shannon_index_covid_outbreak by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = inverse_shannon_index_covid), 
             size = 2.5, color = "#b8d5e8") +
  geom_line(predict_o, mapping = aes(x = x_pred, y = y_mean),
            color = "#2c6488", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_o, mapping = aes(x = x_pred, y = y_mean, ymin = y_low, ymax = y_high),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#2c6488", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Inverse shannon index") +
  scale_y_continuous(limits = c(0.15,0.3), breaks = seq(0.15,0.3,0.05)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()



model <- gam(inverse_shannon_index_covidsy~sei,data = var_cityoutbreak_1)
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

pdf("D:/covid/data/figs/update/Fig inverse_shannon_index_covidsy_outbreak by sei.pdf", width=6, height=6)
ggplot() +
  geom_point(var_cityoutbreak_1, mapping = aes(x = sei, y = inverse_shannon_index_covidsy), 
             size = 2.5, color = "#b8d5e8") +
  geom_line(predict_o, mapping = aes(x = x_pred, y = y_mean),
            color = "#2c6488", alpha = 0.9, linewidth = 1.1) +
  geom_ribbon(predict_o, mapping = aes(x = x_pred, y = y_mean, ymin = y_low, ymax = y_high),
              alpha = 0.15, linetype = 2, linewidth = 0.75, 
              color = "#2c6488", fill = NA) + 
  labs(x = "socio-economic index (SEI)", y = "Inverse shannon index") +
  scale_y_continuous(limits = c(0.16,0.32), breaks = seq(0.16,0.32,0.04)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme
dev.off()
