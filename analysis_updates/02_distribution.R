
source("D:/covid/data/analyse/code/01_data_prepare.R")

#提取noise
data$date <- as.Date(data$date)
case_0_sequences <- data[FALSE, ]
for (i in seq_len(ncity)) {
  print(i)
  data_n <- data[which(data$CODE == k[i]), ]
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
  temp <- data_n[selected, ]
  case_0_sequences <- rbind(case_0_sequences,temp)
}
case_0_sequences$covid[case_0_sequences$covid==0] <- NA
case_0_sequences$covidsy[case_0_sequences$covidsy==0] <- NA
#提取outbreak
case_1_sequences <- data[FALSE, ]
for (i in seq_len(ncity)) {
  print(i)
  data_n <- data[which(data$CODE == k[i]), ]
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
  temp <- data_n[selected, ]
  case_1_sequences <- rbind(case_1_sequences,temp)
}
case_1_sequences$covid[case_1_sequences$covid==0] <- NA
case_1_sequences$covidsy[case_1_sequences$covidsy==0] <- NA


library(fitdistrplus)
library(actuar)
covid <- as.numeric(na.omit(case_0_sequences$covid))
fg1 <- fitdist(covid, "gamma")
fln1 <- fitdist(covid, "lnorm")
fw1 <- fitdist(covid, "weibull")
fn1 <- fitdist(covid, "norm")

result <- paste("gamma", fg1$aic,"\n", "lnorm", fln1$aic,"\n", "weibull", fw1$aic,"\n", "norm", fn1$aic)
cat("AIC","\n", result)

noise_1 <- gofstat(list(fg1,fln1,fw1,fn1),fitnames=c("gamma","lnorm","weibull","norm"))
noise_1 <- capture.output(print(noise_1))

write.csv(noise_1, file = "D:/covid/data/distribution_noise_covid.csv", row.names = FALSE)

fg1_noise <- fg1
fln1_noise <- fln1
fw1_noise <- fw1
fn1_noise <- fn1

covidsy <- as.numeric(na.omit(case_0_sequences$covidsy))
fg2 <- fitdist(covidsy, "gamma")
fln2 <- fitdist(covidsy, "lnorm")
fw2 <- fitdist(covidsy, "weibull")
fn2 <- fitdist(covidsy, "norm")

result <- paste("gamma", fg2$aic,"\n", "lnorm", fln2$aic,"\n", "weibull", fw2$aic,"\n", "norm", fn2$aic)
cat("AIC","\n", result)

noise_2 <- gofstat(list(fg2,fln2,fw2,fn2),fitnames=c("gamma","lnorm","weibull","norm"))
noise_2 <- capture.output(print(noise_2))

write.csv(noise_2, file = "D:/covid/data/distribution_noise_covidsy.csv", row.names = FALSE)

fg2_noise <- fg2
fln2_noise <- fln2
fw2_noise <- fw2
fn2_noise <- fn2

#############################################################################################
covid <- as.numeric(na.omit(case_1_sequences$covid))
fg1 <- fitdist(covid, "gamma")
fln1 <- fitdist(covid, "lnorm")
fw1 <- fitdist(covid, "weibull")
fn1 <- fitdist(covid, "norm")

result <- paste("gamma", fg1$aic,"\n", "lnorm", fln1$aic,"\n", "weibull", fw1$aic,"\n", "norm", fn1$aic)
cat("AIC","\n", result)

outbreak_1 <- gofstat(list(fg1,fln1,fw1,fn1),fitnames=c("gamma","lnorm","weibull","norm"))
outbreak_1 <- capture.output(print(outbreak_1))

write.csv(outbreak_1, file = "D:/covid/data/distribution_outbreak_covid.csv", row.names = FALSE)

covidsy <- as.numeric(na.omit(case_1_sequences$covidsy))
fg2 <- fitdist(covidsy, "gamma")
fln2 <- fitdist(covidsy, "lnorm")
fw2 <- fitdist(covidsy, "weibull")
fn2 <- fitdist(covidsy, "norm")

result <- paste("gamma", fg2$aic,"\n", "lnorm", fln2$aic,"\n", "weibull", fw2$aic,"\n", "norm", fn2$aic)
cat("AIC","\n", result)

outbreak_2 <- gofstat(list(fg2,fln2,fw2,fn2),fitnames=c("gamma","lnorm","weibull","norm"))
outbreak_2 <- capture.output(print(outbreak_2))

write.csv(outbreak_2, file = "D:/covid/data/distribution_outbreak_covidsy.csv", row.names = FALSE)

########################################################################################
pdf("D:/covid/data/figs/Fig covid-noise distribution.pdf", width=8, height=6)
ggplot(case_0_sequences, aes(x = covid)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 1, fill = "white", color = "black",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  stat_function(fun = dnorm, args = list(mean = fn1_noise$estimate[1], sd = fn1_noise$estimate[2]), color = "#4b6062", linewidth = 0.8, n = 1000) +
  stat_function(fun = dlnorm, args = list(meanlog = fln1_noise$estimate[1], sdlog = fln1_noise$estimate[2]), color = "#ff4f4c", linewidth = 0.8, n = 1000) +
  stat_function(fun = dgamma, args = list(shape = fg1_noise$estimate[1], rate = fg1_noise$estimate[2]), color = "#45d0bd", linewidth = 0.8, n = 1000) +
  stat_function(fun = dweibull, args = list(shape = fw1_noise$estimate[1], scale = fw1_noise$estimate[2]), color = "#6a1b9a", linewidth = 0.8, n = 1000) +
  coord_trans(x = squash_axis(4, 20, 16))+
  scale_x_continuous(breaks = c(seq(0,4,1),12,20)) +
  scale_y_continuous(limits = c(0,1.2), breaks = seq(0,1.2,0.2)) +
  labs(title = "Histogram with Fitted Density Curve(Covid-19)", x = "Values", y = "Density") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/Fig covidsy-noise distribution.pdf", width=8, height=6)
ggplot(case_0_sequences, aes(x = covidsy)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 1, fill = "white", color = "black",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  stat_function(fun = dnorm, args = list(mean = fn2_noise$estimate[1], sd = fn2_noise$estimate[2]), color = "#4b6062", size = 0.8, n = 1000) +
  stat_function(fun = dlnorm, args = list(meanlog = fln2_noise$estimate[1], sdlog = fln2_noise$estimate[2]), color = "#ff4f4c", size = 0.8, n = 1000) +
  stat_function(fun = dgamma, args = list(shape = fg2_noise$estimate[1], rate = fg2_noise$estimate[2]), color = "#45d0bd", size = 0.8, n = 1000) +
  stat_function(fun = dweibull, args = list(shape = fw2_noise$estimate[1], scale = fw2_noise$estimate[2]), color = "#6a1b9a", size = 0.8, n = 1000) +
  coord_trans(x = squash_axis(4, 20, 16))+
  scale_x_continuous(breaks = c(seq(0,4,1),12,20)) +
  scale_y_continuous(limits = c(0,1.4), breaks = seq(0,1.4,0.2)) +
  labs(title = "Histogram with Fitted Density Curve(Covid-19 Symptoms)", x = "Values", y = "Density") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/Fig covid-outbreak distribution.pdf", width=8, height=6)
ggplot(case_1_sequences, aes(x = covid)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 1, fill = "white", color = "black",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  stat_function(fun = dnorm, args = list(mean = fn1$estimate[1], sd = fn1$estimate[2]), color = "#4b6062", size = 0.8, n = 1000) +
  stat_function(fun = dlnorm, args = list(meanlog = fln1$estimate[1], sdlog = fln1$estimate[2]), color = "#ff4f4c", size = 0.8, n = 1000) +
  stat_function(fun = dgamma, args = list(shape = fg1$estimate[1], rate = fg1$estimate[2]), color = "#45d0bd", size = 0.8, n = 1000) +
  stat_function(fun = dweibull, args = list(shape = fw1$estimate[1], scale = fw1$estimate[2]), color = "#6a1b9a", size = 0.8, n = 1000) +
  coord_trans(x = squash_axis(4, 20, 16))+
  scale_x_continuous(breaks = c(seq(0,4,1),12,20)) +
  scale_y_continuous(limits = c(0,1.2), breaks = seq(0,1.2,0.2)) +
  labs(title = "Histogram with Fitted Density Curve(Covid-19)", x = "Values", y = "Density") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/Fig covidsy-outbreak distribution.pdf", width=8, height=6)
ggplot(case_1_sequences, aes(x = covidsy)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 1, fill = "white", color = "black",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  stat_function(fun = dnorm, args = list(mean = fn2$estimate[1], sd = fn2$estimate[2]), color = "#4b6062", size = 0.8, n = 1000) +
  stat_function(fun = dlnorm, args = list(meanlog = fln2$estimate[1], sdlog = fln2$estimate[2]), color = "#ff4f4c", size = 0.8, n = 1000) +
  stat_function(fun = dgamma, args = list(shape = fg2$estimate[1], rate = fg2$estimate[2]), color = "#45d0bd", size = 0.8, n = 1000) +
  stat_function(fun = dweibull, args = list(shape = fw2$estimate[1], scale = fw2$estimate[2]), color = "#6a1b9a", size = 0.8, n = 1000) +
  coord_trans(x = squash_axis(4, 20, 16))+
  scale_x_continuous(breaks = c(seq(0,4,1),12,20)) +
  scale_y_continuous(limits = c(0,1.4), breaks = seq(0,1.4,0.2)) +
  labs(title = "Histogram with Fitted Density Curve(Covid-19 Symptoms)", x = "Values", y = "Density") +
  mytheme
dev.off()

case_0_sequences$sei_index <- NA
case_0_sequences$sei_index[case_0_sequences$sei>=0 & case_0_sequences$sei<0.33] <- 1
case_0_sequences$sei_index[case_0_sequences$sei>=0.33 & case_0_sequences$sei<0.67] <- 2
case_0_sequences$sei_index[case_0_sequences$sei>=0.67 & case_0_sequences$sei<=1] <- 3

case_1_sequences$sei_index <- NA
case_1_sequences$sei_index[case_1_sequences$sei>=0 & case_1_sequences$sei<0.33] <- 1
case_1_sequences$sei_index[case_1_sequences$sei>=0.33 & case_1_sequences$sei<0.67] <- 2
case_1_sequences$sei_index[case_1_sequences$sei>=0.67 & case_1_sequences$sei<=1] <- 3

data$sei_index <- NA
data$sei_index[data$sei>=0 & data$sei<0.33] <- 1
data$sei_index[data$sei>=0.33 & data$sei<0.67] <- 2
data$sei_index[data$sei>=0.67 & data$sei<=1] <- 3

covid_1 <- as.numeric(na.omit(case_0_sequences$covid[case_0_sequences$sei_index==1]))
fln_c_1_0 <- fitdist(covid_1, "lnorm")
covid_2 <- as.numeric(na.omit(case_0_sequences$covid[case_0_sequences$sei_index==2]))
fln_c_2_0 <- fitdist(covid_2, "lnorm")
covid_3 <- as.numeric(na.omit(case_0_sequences$covid[case_0_sequences$sei_index==3]))
fln_c_3_0 <- fitdist(covid_3, "lnorm")

result <- paste("low", fln_c_1_0$estimate[1],"\n", "middle", fln_c_2_0$estimate[1],"\n", 
                "high", fln_c_3_0$estimate[1])
cat("characteristics","\n", result)

covid_1 <- as.numeric(na.omit(case_1_sequences$covid[case_1_sequences$sei_index==1]))
fln_c_1_1 <- fitdist(covid_1, "lnorm")
covid_2 <- as.numeric(na.omit(case_1_sequences$covid[case_1_sequences$sei_index==2]))
fln_c_2_1 <- fitdist(covid_2, "lnorm")
covid_3 <- as.numeric(na.omit(case_1_sequences$covid[case_1_sequences$sei_index==3]))
fln_c_3_1 <- fitdist(covid_3, "lnorm")

result <- paste("low", fln_c_1_1$estimate[1],"\n", "middle", fln_c_2_1$estimate[1],"\n", 
                "high", fln_c_3_1$estimate[1])
cat("characteristics","\n", result)

pdf("D:/covid/data/figs/update/Fig noise-outbreak-sei covid baseplot.pdf", width=8, height=6)
ggplot() +
  geom_smooth(case_0_sequences,
              mapping = aes(x = sei, y = covid), 
              formula = y~s(x,k=3),
              color = "#e71d34", fill = "#faced3") +
  geom_smooth(case_1_sequences,
              mapping = aes(x = sei, y = covid),
              formula = y~s(x,k=3),
              color = "#0595c9", fill = "#bcecfd") +
  scale_y_continuous(limits = c(0,3), breaks = seq(0,3,0.5)) +
  theme_minimal()
dev.off()

case_0 <- case_0_sequences %>%
  group_by(sei) %>%
  summarize(covid = mean(covid, na.rm = TRUE))
case_1 <- case_1_sequences %>%
  group_by(sei) %>%
  summarize(covid = mean(covid, na.rm = TRUE))

ggplot() +
  geom_point(case_0,
              mapping = aes(x = sei, y = covid), 
              color = "#e71d34", alpha = 0.4) +
  geom_point(case_1,
              mapping = aes(x = sei, y = covid),
              color = "#0595c9", alpha = 0.4) +
  geom_smooth(case_0,
              mapping = aes(x = sei, y = covid), 
              formula = y~s(x,k=5), method = "gam",
              color = "#e71d34", fill = "#faced3") +
  geom_smooth(case_1,
              mapping = aes(x = sei, y = covid),
              formula = y~s(x,k=5), method = "gam",
              color = "#0595c9", fill = "#bcecfd") +
  scale_y_continuous(limits = c(0,3), breaks = seq(0,3,0.5)) +
  theme_minimal()


covid_n <- as.numeric(na.omit(case_0_sequences$covid))
fln_n <- fitdist(covid_n, "lnorm")
covid_o <- as.numeric(na.omit(case_1_sequences$covid))
fln_o <- fitdist(covid_o, "lnorm")

mean_n <- fln_n$estimate[1]
sd_n <- fln_n$estimate[2]
x_n <- seq(0, 3, length.out = 100)
y_n <- dlnorm(x_n, mean_n, sd_n)
mean_o <- fln_o$estimate[1]
sd_o <- fln_o$estimate[2]
x_o <- seq(0, 3, length.out = 100)
y_o <- dlnorm(x_o, mean_o, sd_o)

covid_1 <- as.numeric(na.omit(data$covid[data$sei_index==1&data$covid>0]))
fln_c_1 <- fitdist(covid_1, "lnorm")
covid_2 <- as.numeric(na.omit(data$covid[data$sei_index==2&data$covid>0]))
fln_c_2 <- fitdist(covid_2, "lnorm")
covid_3 <- as.numeric(na.omit(data$covid[data$sei_index==3&data$covid>0]))
fln_c_3 <- fitdist(covid_3, "lnorm")

mean_n_1 <- fln_c_1$estimate[1]
sd_n_1 <- fln_c_1$estimate[2]
x_n_1 <- seq(0, 3, length.out = 100)
y_n_1 <- dlnorm(x_n_1, mean_n_1, sd_n_1)
mean_n_2 <- fln_c_2$estimate[1]
sd_n_2 <- fln_c_2$estimate[2]
x_n_2 <- seq(0, 3, length.out = 100)
y_n_2 <- dlnorm(x_n_2, mean_n_2, sd_n_2)
mean_n_3 <- fln_c_3$estimate[1]
sd_n_3 <- fln_c_3$estimate[2]
x_n_3 <- seq(0, 3, length.out = 100)
y_n_3 <- dlnorm(x_n_3, mean_n_3, sd_n_3)

pdf("D:/covid/data/figs/update/Fig noise-outbreak covid Probability distribution.pdf", width=8, height=6)
ggplot() +
  geom_line(aes(x = x_n, y = y_n), color = "#e71d34") +
  geom_ribbon(aes(x = x_n, y = y_n, ymin = 0, ymax = y_n),
              alpha = 0.4, linetype = 0, fill = "#faced3") +
  geom_line(aes(x = x_o, y = y_o), color = "#0595c9") +
  geom_ribbon(aes(x = x_o, y = y_o, ymin = 0, ymax = y_o),
              alpha = 0.4, linetype = 0, fill = "#bcecfd") +
  labs(x = "Signal variable", y = "Probability distribution") +
  scale_x_continuous(limits = c(0,3), breaks = seq(0,3,0.5)) +
  theme_minimal()
dev.off()


pdf("D:/covid/data/figs/update/Fig sei covid Probability distribution.pdf", width=8, height=6)
ggplot() +
  geom_line(aes(x = x_n_3, y = y_n_3), color = "#33c096") +
  geom_ribbon(aes(x = x_n_3, y = y_n_3, ymin = 0, ymax = y_n_3),
              alpha = 0.2, linetype = 0, fill = "#33c096") +
  geom_line(aes(x = x_n_2, y = y_n_2), color = "#a566c9") +
  geom_ribbon(aes(x = x_n_2, y = y_n_2, ymin = 0, ymax = y_n_2),
              alpha = 0.2, linetype = 0, fill = "#a566c9") +
  geom_line(aes(x = x_n_1, y = y_n_1), color = "#fed927") +
  geom_ribbon(aes(x = x_n_1, y = y_n_1, ymin = 0, ymax = y_n_1),
              alpha = 0.2, linetype = 0, fill = "#fed927") +
  labs(x = "Signal variable", y = "Probability distribution") +
  scale_x_continuous(limits = c(0,3), breaks = seq(0,3,0.5)) +
  theme_minimal()
dev.off()



pdf("D:/covid/data/figs/Fig noise-outbreak covid distribution.pdf", width=8, height=6)
ggplot() +
  geom_histogram(case_1_sequences,
                 mapping = aes(x = covid, y = after_stat(density)), 
                 binwidth = 1, fill = "#e9f0d6", color = "#cbda9d",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  geom_histogram(case_0_sequences,
                 mapping = aes(x = covid, y = after_stat(density)), 
                 binwidth = 1, fill = "#e0eefa", color = "#7bb8e9",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  stat_function(fun = dlnorm, 
                args = list(meanlog = fln_o$estimate[1], sdlog = fln_o$estimate[2]),
                color = "#cbda9d", size = 0.8, n = 1000) +
  stat_function(fun = dlnorm, 
                args = list(meanlog = fln_n$estimate[1], sdlog = fln_n$estimate[2]),
                color = "#7bb8e9", size = 0.8, n = 1000) +
  coord_trans(x = squash_axis(4, 20, 16))+
  scale_x_continuous(breaks = c(seq(0,3,0.5),12,20)) +
  scale_y_continuous(limits = c(0,1.2), breaks = seq(0,1.2,0.2)) +
  labs(title = "Histogram with Fitted Density Curve(Covid-19)", x = "Values", y = "Frequency") +
  mytheme
dev.off()

covidsy_n <- as.numeric(na.omit(case_0_sequences$covidsy))
fln_n <- fitdist(covidsy_n, "lnorm")
covidsy_o <- as.numeric(na.omit(case_1_sequences$covidsy))
fln_o <- fitdist(covidsy_o, "lnorm")

pdf("D:/covid/data/figs/Fig noise-outbreak covidsy distribution.pdf", width=8, height=6)
ggplot() +
  geom_histogram(case_1_sequences,
                 mapping = aes(x = covidsy, y = after_stat(density)), 
                 binwidth = 1, fill = "#e9f0d6", color = "#cbda9d",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  geom_histogram(case_0_sequences,
                 mapping = aes(x = covidsy, y = after_stat(density)), 
                 binwidth = 1, fill = "#e0eefa", color = "#7bb8e9",
                 breaks = c(seq(0,4,0.2),seq(4.01,20.01,2))) +
  stat_function(fun = dlnorm, 
                args = list(meanlog = fln_o$estimate[1], sdlog = fln_o$estimate[2]),
                color = "#cbda9d", size = 0.8, n = 1000) +
  stat_function(fun = dlnorm, 
                args = list(meanlog = fln_n$estimate[1], sdlog = fln_n$estimate[2]),
                color = "#7bb8e9", size = 0.8, n = 1000) +
  coord_trans(x = squash_axis(4, 20, 16))+
  scale_x_continuous(breaks = c(seq(0,4,1),12,20)) +
  scale_y_continuous(limits = c(0,1.4), breaks = seq(0,1.4,0.2)) +
  labs(title = "Histogram with Fitted Density Curve(Covid-19 Symptoms)", x = "Values", y = "Frequency") +
  mytheme
dev.off()
