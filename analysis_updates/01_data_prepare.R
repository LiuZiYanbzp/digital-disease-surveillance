rm(list = ls())
#  select other packages
packages <- c("data.table", "tidyverse", "sf", "sp", "spdep", "fitdistrplus", "dplyr", "stats", 
              "PerformanceAnalytics", "dlnm", "tsModel", "hydroGOF","RColorBrewer", "zoo",
              "xts", "forecast", "reshape2", "geofacet", "ggpubr", "ggthemes", "Mfuzz", 
              "openxlsx", "splines", "mgcv", "readxl","writexl","rms")

# install.packages
# Mfuzz包的安装方式为：BiocManager::install("Mfuzz")
# lapply(packages, install.packages, character.only = TRUE)

# load packages
lapply(packages, library, character.only = TRUE)

Sys.setlocale(category = "LC_ALL", locale = "en_US.UTF-8")
source("D:/covid/data/analyse/code/00_plot_function.R")

data <- read.csv("D:/covid/data/merged_data.csv",header = T, fileEncoding = "UTF-8")
data$date <- as.Date(data$date)

data$variant <- NA
data$variant[data$date<=as.Date('2021-01-17')&data$date>=as.Date('2020-01-01')] <-  "pre-Alpha"
data$variant[data$date<=as.Date('2021-05-20')&data$date>=as.Date('2021-01-18')] <-  "Alpha"
data$variant[data$date<=as.Date('2021-12-08')&data$date>=as.Date('2021-05-22')] <-  "Delta"
data$variant[data$date<=as.Date('2022-09-30')&data$date>=as.Date('2021-12-10')] <-  "Omicron"

data$generation <- NA
data$generation[data$date<=as.Date('2021-05-20')&data$date>=as.Date('2021-01-18')] <-  5.5
data$generation[data$date<=as.Date('2021-12-08')&data$date>=as.Date('2021-05-22')] <-  4.7
data$generation[data$date<=as.Date('2022-09-30')&data$date>=as.Date('2021-12-10')] <-  2.38

pca_result_all <- read.xlsx("D:\\covid\\data\\sei_pca.xlsx")
sei_values <- pca_result_all[,c("CODE","sei_value")]
sei_values$sei <- (sei_values$sei_value - min(sei_values$sei_value)) / (max(sei_values$sei_value) - min(sei_values$sei_value))
sei_re <- arrange(sei_values, sei)
sei_city <- sort(sei_re$sei)
cdf <- (1:length(sei_city)) / (length(sei_city) + 1)
uniform_quantiles <- qunif(cdf)
normal_quantiles <- qnorm(uniform_quantiles)
hist(normal_quantiles, breaks = 20, main = "Transformed Data (Approximately Normal)")
normal_quantiles_1 <- (normal_quantiles - min(normal_quantiles)) / (max(normal_quantiles) - min(normal_quantiles))
sei_values <- data.frame(sei_re,normal_quantiles_1)
colnames(sei_values)[3:4] <- c("sei_origin" ,"sei")

sei_values$sei <- (sei_values$sei - min(sei_values$sei)) / (max(sei_values$sei) - min(sei_values$sei))
data <- full_join(data,sei_values, by = c("CODE" = "CODE"))
summary(data)

int18 <- read.csv("D:/covid/data/各城市互联网普及情况2018.csv",fileEncoding = "UTF-8-BOM",header = T)
int19 <- read.csv("D:/covid/data/各城市互联网普及情况2019.csv",fileEncoding = "UTF-8-BOM",header = T)
int20 <- read.csv("D:/covid/data/各城市互联网普及情况2020.csv",fileEncoding = "UTF-8-BOM",header = T)

internet <- full_join(int18, int19, by = c("city" = "city"))
internet <- full_join(internet, int20, by = c("city" = "city"))
internet <- internet[,c(1,3,5,7)]

colnames(internet) <- c("city", "2018", "2019", "2020")

t_internet <- internet[1:6,]

# 转换数据框到长格式
long_internet <- pivot_longer(internet, cols = -city, names_to = "Year", values_to = "InternetRate")

# 修改 Year 列的数据类型为整数
long_internet$Year <- as.integer(long_internet$Year)

# 加载必要的包
library(stats)

int20_21 <- data.frame()
for (i in unique(long_internet$city)) {
  print(i)
  long_data <- long_internet[long_internet$city==i,]
  new_data <- data.frame(Year = c(2021, 2022))
  if (sum(is.na(long_data$InternetRate))<3) {
    lm_model <- lm(InternetRate ~ Year, data = long_data)
    predictions <- data.frame(
      city = c(i,i),
      Year = c(2021, 2022),
      InternetRate = predict(lm_model, newdata = new_data))
    if (min(predictions$InternetRate) <= max(long_data$InternetRate,na.rm = TRUE)) {
      predictions$InternetRate[1] <- max(long_data$InternetRate,na.rm = TRUE)
      predictions$InternetRate[2] <- max(long_data$InternetRate,na.rm = TRUE)
    }
    int20_21 <- rbind(int20_21,predictions)
  } else {
    predictions <- data.frame(
      city = c(i,i),
      Year = c(2021, 2022),
      InternetRate = c(NA, NA))
    int20_21 <- rbind(int20_21,predictions)
  }
}

long_internet <- rbind(long_internet, int20_21)

data$Year <- data$date
data$Year <- year(data$date)
data <- merge(data, long_internet, by = c("city", "Year"))

data$covid <- data$covid/data$InternetRate
data$covidsy <- data$covidsy/data$InternetRate
#data$covid <- data$covid/data$Popu_million
#data$covidsy <- data$covidsy/data$Popu_million
data$covid <- data$covid*100
data$covidsy <- data$covidsy*100


#设置index
ndate <- length(unique(data$date))
ncity <- length(unique(data$CODE))
k <- unique(data$CODE)

for (j in 1:ncity)
{
  data$city_index[data$CODE == k[j]] <- j 
}
