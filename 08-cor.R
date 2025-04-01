library(energy)
library(ROCR)
covid_warning <- read.csv("D:/covid/data/warning_covid.csv",header = T, fileEncoding = "UTF-8")
covidsy_warning <- read.csv("D:/covid/data/warning_covidsy.csv",header = T, fileEncoding = "UTF-8")
covid_warning <- covid_warning[!is.na(covid_warning$false1),]
covidsy_warning <- covidsy_warning[!is.na(covidsy_warning$false1),]
city_code <- data.frame(covid_warning$CODE)

####################################################################################
lag <- c(3,7,14,21)
sample_length <- 30 
num_samples <- 1000 
pearson_correlations <- numeric(num_samples)
cor_lag <- list()
for (k in 1:4) {
  model_lag <- lag[k]
  df.cor <- data.frame()
  for (i in 1:nrow(city_code)) {
    print(i)
    
    code <- city_code$covid_warning.CODE[i]
    temp <- data[data$CODE == code,]
    
    predict.table <- read.csv(file = paste("D:/covid/data/figs/model/ar/incidence/covid/lag",model_lag,"-30/predict_",code,"_covid.csv"))
    
    predict.table$date <- as.Date(predict.table$date)
    test.table <- predict.table[predict.table$date > as.Date('2021-03-01'),]
    
    for (j in 1:num_samples) {
      sample_indices <- sample(1:nrow(test.table), sample_length, replace = FALSE)
      sub_sample <- test.table[sample_indices, ]
      
      pearson_correlations[j] <- cor(sub_sample$cases, sub_sample$predict)
    }
    
    pearson_correlations <- na.omit(pearson_correlations)
    pearson_correlations <- pearson_correlations[pearson_correlations > 0]
    cor.table <- data.frame(CODE = code, 
                            cor_median = median(pearson_correlations), 
                            cor_mean = mean(pearson_correlations))
    df.cor <- rbind(df.cor, cor.table) 
  }
  cor_lag[[k]] <- df.cor
}

ar_cor <- do.call(cbind, cor_lag)
ar_cor <- ar_cor[,-c(4,7,10)]
colnames(ar_cor) <- c("CODE","lag3_median","lag3_mean","lag7_median","lag7_mean",
                      "lag14_median","lag14_mean","lag21_median","lag21_mean")
summary(ar_cor)
ar_cor <- full_join(ar_cor, sei_values, by = c("CODE" = "CODE"))
ar_cor <- ar_cor[!is.na(ar_cor$lag3_median),]
#ar_cor <- ar_cor[ar_cor$CODE != 350100,]
#ar_cor <- ar_cor[ar_cor$CODE != 440600,]
ar_cor$sei <- (ar_cor$sei - min(ar_cor$sei)) / (max(ar_cor$sei) - min(ar_cor$sei))

ggplot(ar_cor, aes(x = sei)) +
  geom_point(aes(y = lag3_mean), 
             size = 2.5, color = "pink") +
  geom_point(aes(y = lag7_mean), 
             size = 2.5, color = "yellow") +
  geom_point(aes(y = lag14_mean), 
             size = 2.5, color = "lightgreen") +
  geom_point(aes(y = lag21_mean), 
             size = 2.5, color = "lightblue") +
  geom_smooth(aes(y = lag3_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "pink", fill = "pink") +
  geom_smooth(aes(y = lag7_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "yellow", fill = "yellow") +
  geom_smooth(aes(y = lag14_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "lightgreen", fill = "lightgreen") +
  geom_smooth(aes(y = lag21_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "lightblue", fill = "lightblue") +
  labs(x = "socio-economic index (SEI)", y = "Correlation") +
  #scale_y_continuous(limits = c(0.35,1.05), breaks = seq(0.4,1,0.2)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme

ar_cor$sei_cut <- cut(ar_cor$sei, breaks = 3, labels = FALSE)
ar_cor <- ar_cor %>%
  mutate(sei_level = case_when(
    sei_cut == 1 ~ "low",
    sei_cut == 2 ~ "middle",
    sei_cut == 3 ~ "high",
    TRUE ~ NA_character_  
  ))
my_comparisons <- list(c("low", "middle"), c("low", "high"), c("middle", "high"))
ar_cor$sei_level <- factor(ar_cor$sei_level, levels = c("low", "middle", "high"), ordered = TRUE)

pdf("D:/covid/data/figs/update/Fig covid lag3 window21-ar box.pdf", width=6, height=6)
ggplot(data = ar_cor, aes(x = sei_level, y = lag3_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag7 window21-ar box.pdf", width=6, height=6)
ggplot(data = ar_cor, aes(x = sei_level, y = lag7_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag14 window21-ar box.pdf", width=6, height=6)
ggplot(data = ar_cor, aes(x = sei_level, y = lag14_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag21 window21-ar box.pdf", width=6, height=6)
ggplot(data = ar_cor, aes(x = sei_level, y = lag21_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

####################################################################################
sample_length <- 30 
pearson_correlations <- numeric(num_samples)
cor_lag <- list()
for (k in 1:4) {
  model_lag <- lag[k]
  df.cor <- data.frame()
  for (i in 1:nrow(city_code)) {
    print(i)
    
    code <- city_code$covid_warning.CODE[i]
    temp <- data[data$CODE == code,]
    
    predict.table <- read.csv(file = paste("D:/covid/data/figs/model/si/incidence/covid/lag",model_lag,"-30/predict_",code,"_covid.csv"))
    
    predict.table$date <- as.Date(predict.table$date)
    test.table <- predict.table[predict.table$date > as.Date('2021-03-01'),]
    
    for (j in 1:num_samples) {
      sample_indices <- sample(1:nrow(test.table), sample_length, replace = FALSE)
      sub_sample <- test.table[sample_indices, ]
      
      pearson_correlations[j] <- cor(sub_sample$cases, sub_sample$predict)
    }
    
    pearson_correlations <- na.omit(pearson_correlations)
    pearson_correlations <- pearson_correlations[pearson_correlations > 0]
    cor.table <- data.frame(CODE = code, 
                            cor_median = median(pearson_correlations), 
                            cor_mean = mean(pearson_correlations))
    df.cor <- rbind(df.cor, cor.table) 
  }
  cor_lag[[k]] <- df.cor
}

si_cor <- do.call(cbind, cor_lag)
si_cor <- si_cor[,-c(4,7,10)]
colnames(si_cor) <- c("CODE","lag3_median","lag3_mean","lag7_median","lag7_mean",
                      "lag14_median","lag14_mean","lag21_median","lag21_mean")
summary(si_cor)
si_cor <- full_join(si_cor, sei_values, by = c("CODE" = "CODE"))
si_cor <- si_cor[!is.na(si_cor$lag3_median),]
#si_cor <- si_cor[si_cor$CODE != 350100,]
#si_cor <- si_cor[si_cor$CODE != 440600,]
si_cor$sei <- (si_cor$sei - min(si_cor$sei)) / (max(si_cor$sei) - min(si_cor$sei))

ggplot(si_cor, aes(x = sei)) +
  geom_point(aes(y = lag3_mean), 
             size = 2.5, color = "pink") +
  geom_point(aes(y = lag7_mean), 
             size = 2.5, color = "yellow") +
  geom_point(aes(y = lag14_mean), 
             size = 2.5, color = "lightgreen") +
  geom_point(aes(y = lag21_mean), 
             size = 2.5, color = "lightblue") +
  geom_smooth(aes(y = lag3_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "pink", fill = "pink") +
  geom_smooth(aes(y = lag7_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "yellow", fill = "yellow") +
  geom_smooth(aes(y = lag14_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "lightgreen", fill = "lightgreen") +
  geom_smooth(aes(y = lag21_mean), method = "lm", alpha = 0.1,
              lwd = 1.5, color = "lightblue", fill = "lightblue") +
  labs(x = "socio-economic index (SEI)", y = "Correlation") +
  #scale_y_continuous(limits = c(0.35,1.05), breaks = seq(0.4,1,0.2)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme

si_cor$sei_cut <- cut(si_cor$sei, breaks = 3, labels = FALSE)
si_cor <- si_cor %>%
  mutate(sei_level = case_when(
    sei_cut == 1 ~ "low",
    sei_cut == 2 ~ "middle",
    sei_cut == 3 ~ "high",
    TRUE ~ NA_character_  
  ))
my_comparisons <- list(c("low", "middle"), c("low", "high"), c("middle", "high"))
si_cor$sei_level <- factor(si_cor$sei_level, levels = c("low", "middle", "high"), ordered = TRUE)

pdf("D:/covid/data/figs/update/Fig covid lag3 window21-si box.pdf", width=6, height=6)
ggplot(data = si_cor, aes(x = sei_level, y = lag3_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag7 window21-si box.pdf", width=6, height=6)
ggplot(data = si_cor, aes(x = sei_level, y = lag7_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag14 window21-si box.pdf", width=6, height=6)
ggplot(data = si_cor, aes(x = sei_level, y = lag14_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag21 window21-si box.pdf", width=6, height=6)
ggplot(data = si_cor, aes(x = sei_level, y = lag21_median, group = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

####################################################################################
sample_length <- 21
pearson_correlations <- numeric(num_samples)
cor_lag <- list()
cut_type <- c(1,5,10)
for (f in 1:3) {
  model_cut <- cut_type[f]
  df.cor_lag <- data.frame()
  for (k in 1:4) {
    model_lag <- lag[k]
    df.cor <- data.frame()
    for (i in 1:nrow(city_code)) {
      print(i)
      
      code <- city_code$covid_warning.CODE[i]
      temp <- data[data$CODE == code,]
      
      predict.table <- read.csv(file = paste("D:/covid/data/figs/model/nslag/incidence/covid/cutoff",model_cut,"type/lag",model_lag,"-7/predict_",code,"_covid.csv"))
      
      predict.table$date <- as.Date(predict.table$date)
      test.table <- predict.table[predict.table$date > as.Date('2021-03-01'),]
      
      for (j in 1:num_samples) {
        sample_indices <- sample(1:nrow(test.table), sample_length, replace = FALSE)
        sub_sample <- test.table[sample_indices, ]
        
        pearson_correlations[j] <- cor(sub_sample$cases, sub_sample$predict)
      }
      
      pearson_correlations <- na.omit(pearson_correlations)
      pearson_correlations <- pearson_correlations[pearson_correlations > 0]
      cor.table <- data.frame(CODE = code, 
                              cor_median = median(pearson_correlations), 
                              cor_mean = mean(pearson_correlations))
      df.cor <- rbind(df.cor, cor.table) 
    }
    df.cor$model_lag <- model_lag
    df.cor_lag <- rbind(df.cor_lag, df.cor)
  }
  cor_lag[[f]] <- df.cor_lag
}

nslag1_cor <- cor_lag[[2]]
summary(nslag1_cor)
nslag1_cor <- full_join(nslag1_cor, sei_values, by = c("CODE" = "CODE"))
nslag1_cor <- nslag1_cor[!is.na(nslag1_cor$cor_mean),]
#nslag1_cor <- nslag1_cor[nslag1_cor$CODE != 350100,]
#nslag1_cor <- nslag1_cor[nslag1_cor$CODE != 440600,]
nslag1_cor$sei <- (nslag1_cor$sei - min(nslag1_cor$sei)) / (max(nslag1_cor$sei) - min(nslag1_cor$sei))
nslag1_cor$model_lag[nslag1_cor$model_lag == 3] <- "lag3_mean"
nslag1_cor$model_lag[nslag1_cor$model_lag == 7] <- "lag7_mean"
nslag1_cor$model_lag[nslag1_cor$model_lag == 14] <- "lag14_mean"
nslag1_cor$model_lag[nslag1_cor$model_lag == 21] <- "lag21_mean"

wide_nslag1_cor <- pivot_wider(data = nslag1_cor, 
                               id_cols = CODE,  # ????????
                               names_from = model_lag,  # ???? model_lag ????????
                               values_from = c(cor_median, cor_mean),  # ?????????? cor_median ?? cor_mean ??
                               names_glue = "model_lag{model_lag}_{.value}")  # ????????????????????
colnames(wide_nslag1_cor) <- c("CODE","lag3_median","lag7_median","lag14_median","lag21_median",
                               "lag3_mean","lag7_mean","lag14_mean","lag21_mean")
wide_nslag1_cor <- full_join(wide_nslag1_cor, sei_values, by = c("CODE" = "CODE"))
wide_nslag1_cor <- wide_nslag1_cor[!is.na(wide_nslag1_cor$lag3_median),]
wide_nslag1_cor$sei <- (wide_nslag1_cor$sei - min(wide_nslag1_cor$sei)) / (max(wide_nslag1_cor$sei) - min(wide_nslag1_cor$sei))

wide_nslag1_cor$sei_cut <- cut(wide_nslag1_cor$sei, breaks = 3, labels = FALSE)
wide_nslag1_cor <- wide_nslag1_cor %>%
  mutate(sei_level = case_when(
    sei_cut == 1 ~ "low",
    sei_cut == 2 ~ "middle",
    sei_cut == 3 ~ "high",
    TRUE ~ NA_character_ 
  ))
my_comparisons <- list(c("low", "middle"), c("low", "high"), c("middle", "high"))
wide_nslag1_cor$sei_level <- factor(wide_nslag1_cor$sei_level, levels = c("low", "middle", "high"), ordered = TRUE)

pdf("D:/covid/data/figs/update/Fig covid lag3 window21-nslag-5 box.pdf", width=6, height=6)
ggplot(data = wide_nslag1_cor, aes(x = sei_level, y = lag3_median, digroup = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag7 window21-nslag-5 box.pdf", width=6, height=6)
ggplot(data = wide_nslag1_cor, aes(x = sei_level, y = lag7_median, digroup = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag14 window21-nslag-5 box.pdf", width=6, height=6)
ggplot(data = wide_nslag1_cor, aes(x = sei_level, y = lag14_median, digroup = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag21 window21-nslag-5 box.pdf", width=6, height=6)
ggplot(data = wide_nslag1_cor, aes(x = sei_level, y = lag21_median, digroup = sei_level)) +
  geom_boxplot() +
  stat_compare_means(comparisons=my_comparisons, size = 5.5,
                     method = "t.test", label = "p.format",
                     symnum.args = list(cutpoints = c(0, 0.001, 0.01, 0.05, 0.1), 
                                        symbols = c("***", "**", "*", "."))) +
  labs(y = "Correlation", x = "SEI LEVEL") +
  mytheme
dev.off()

###########################################################################################
result_low <- t.test(wide_nslag1_cor$lag3_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag3_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- t.test(wide_nslag1_cor$lag3_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag3_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- t.test(wide_nslag1_cor$lag3_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag3_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

pdf("D:/covid/data/figs/update/Fig covid lag3 window21-compare-5 box.pdf", width=6, height=6)
ggplot() +
  geom_violin(combined_data, mapping = aes(x = sei_level, y = lag3_median, fill = dataset),
              trim = FALSE, alpha = 0.3) +
  geom_boxplot(combined_data, mapping = aes(x = sei_level, y = lag3_median, fill = dataset),
               width = 0.1, position = position_dodge(0.9)) +
  geom_text(data = text_data, mapping = aes(x = sei_level, y = label, label = label),
            vjust = -0.5, size = 4, y = c(1.1, 1.15, 1.05)) +
  labs(title = "",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0,1.2), breaks = seq(0.0,1.2,0.2)) +
  mytheme
dev.off()

result_low <- t.test(wide_nslag1_cor$lag7_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag7_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- t.test(wide_nslag1_cor$lag7_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag7_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- t.test(wide_nslag1_cor$lag7_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag7_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

pdf("D:/covid/data/figs/update/Fig covid lag7 window21-compare-5 box.pdf", width=6, height=6)
ggplot() +
  geom_violin(combined_data, mapping = aes(x = sei_level, y = lag7_median, fill = dataset),
              trim = FALSE, alpha = 0.3) +
  geom_boxplot(combined_data, mapping = aes(x = sei_level, y = lag7_median, fill = dataset),
               width = 0.1, position = position_dodge(0.9)) +
  geom_text(data = text_data, mapping = aes(x = sei_level, y = label, label = label),
            vjust = -0.5, size = 4, y = c(1.1, 1.15, 1.05)) +
  labs(title = "",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0,1.2), breaks = seq(0.0,1.2,0.2)) +
  mytheme
dev.off()

result_low <- t.test(wide_nslag1_cor$lag14_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag14_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- t.test(wide_nslag1_cor$lag14_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag14_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- t.test(wide_nslag1_cor$lag14_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag14_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

pdf("D:/covid/data/figs/update/Fig covid lag14 window21-compare-5 box.pdf", width=6, height=6)
ggplot() +
  geom_violin(combined_data, mapping = aes(x = sei_level, y = lag14_median, fill = dataset),
              trim = FALSE, alpha = 0.3) +
  geom_boxplot(combined_data, mapping = aes(x = sei_level, y = lag14_median, fill = dataset),
               width = 0.1, position = position_dodge(0.9)) +
  geom_text(data = text_data, mapping = aes(x = sei_level, y = label, label = label),
            vjust = -0.5, size = 4, y = c(1.1, 1.15, 1.05)) +
  labs(title = "",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0,1.2), breaks = seq(0.0,1.2,0.2)) +
  mytheme
dev.off()

result_low <- t.test(wide_nslag1_cor$lag21_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag21_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- t.test(wide_nslag1_cor$lag21_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag21_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- t.test(wide_nslag1_cor$lag21_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag21_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

pdf("D:/covid/data/figs/update/Fig covid lag21 window21-compare-5 box.pdf", width=6, height=6)
ggplot() +
  geom_violin(combined_data, mapping = aes(x = sei_level, y = lag21_median, fill = dataset),
              trim = FALSE, alpha = 0.3) +
  geom_boxplot(combined_data, mapping = aes(x = sei_level, y = lag21_median, fill = dataset),
               width = 0.1, position = position_dodge(0.9)) +
  geom_text(data = text_data, mapping = aes(x = sei_level, y = label, label = label),
            vjust = -0.5, size = 4, y = c(1.1, 1.15, 1.05)) +
  labs(title = "",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0,1.2), breaks = seq(0.0,1.2,0.2)) +
  mytheme
dev.off()



###########################################################################################
result_low <- wilcox.test(wide_nslag1_cor$lag3_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag3_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- wilcox.test(wide_nslag1_cor$lag3_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag3_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- wilcox.test(wide_nslag1_cor$lag3_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag3_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

pdf("D:/covid/data/figs/update/Fig covid lag3 window21-compare-5 box wilcox.pdf", width=6, height=6)
ggplot(combined_data, aes(x = sei_level, y = lag3_median, fill = dataset)) +
  geom_violin(data = subset(combined_data, dataset == "si_cor"),
              aes(x = sei_level, y = lag3_median, fill = dataset),
              width = 0.45, position = position_nudge(x = 0.2),  # Shift right for "GFT"
              trim = FALSE, alpha = 0.5) +
  geom_violin(data = subset(combined_data, dataset == "wide_nslag1_cor"),
              aes(x = sei_level, y = lag3_median, fill = dataset),
              width = 0.45, position = position_nudge(x = -0.2),  # Shift left for "IAS"
              trim = FALSE, alpha = 0.5) +  # Transparency
  geom_boxplot(data = subset(combined_data, dataset == "si_cor"),
               aes(x = sei_level, y = lag3_median),
               width = 0.08, position = position_nudge(x = 0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "GFT"
  geom_boxplot(data = subset(combined_data, dataset == "wide_nslag1_cor"),
               aes(x = sei_level, y = lag3_median),
               width = 0.08, position = position_nudge(x = -0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "IAS"
  labs(title = "Split Violin Plots of IAS and GFT",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0, 1.2), breaks = seq(0.0, 1.2, 0.2)) +
  scale_fill_manual(values = c("wide_nslag1_cor" = "red", "si_cor" = "blue")) +  # Custom colors for datasets
  mytheme  # Custom theme
dev.off()

result_low <- wilcox.test(wide_nslag1_cor$lag7_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag7_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- wilcox.test(wide_nslag1_cor$lag7_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag7_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- wilcox.test(wide_nslag1_cor$lag7_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag7_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

pdf("D:/covid/data/figs/update/Fig covid lag7 window21-compare-5 box wilcox.pdf", width=6, height=6)
ggplot(combined_data, aes(x = sei_level, y = lag7_median, fill = dataset)) +
  geom_violin(data = subset(combined_data, dataset == "si_cor"),
              aes(x = sei_level, y = lag7_median, fill = dataset),
              width = 0.45, position = position_nudge(x = 0.2),  # Shift right for "GFT"
              trim = FALSE, alpha = 0.5) +
  geom_violin(data = subset(combined_data, dataset == "wide_nslag1_cor"),
              aes(x = sei_level, y = lag7_median, fill = dataset),
              width = 0.45, position = position_nudge(x = -0.2),  # Shift left for "IAS"
              trim = FALSE, alpha = 0.5) +  # Transparency
  geom_boxplot(data = subset(combined_data, dataset == "si_cor"),
               aes(x = sei_level, y = lag7_median),
               width = 0.08, position = position_nudge(x = 0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "GFT"
  geom_boxplot(data = subset(combined_data, dataset == "wide_nslag1_cor"),
               aes(x = sei_level, y = lag7_median),
               width = 0.08, position = position_nudge(x = -0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "IAS"
  labs(title = "Split Violin Plots of IAS and GFT",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0, 1.2), breaks = seq(0.0, 1.2, 0.2)) +
  scale_fill_manual(values = c("wide_nslag1_cor" = "red", "si_cor" = "blue")) +  # Custom colors for datasets
  mytheme  # Custom theme
dev.off()

result_low <- wilcox.test(wide_nslag1_cor$lag14_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag14_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- wilcox.test(wide_nslag1_cor$lag14_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag14_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- wilcox.test(wide_nslag1_cor$lag14_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag14_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

pdf("D:/covid/data/figs/update/Fig covid lag14 window21-compare-5 box wilcox.pdf", width=6, height=6)
ggplot(combined_data, aes(x = sei_level, y = lag14_median, fill = dataset)) +
  geom_violin(data = subset(combined_data, dataset == "si_cor"),
              aes(x = sei_level, y = lag14_median, fill = dataset),
              width = 0.45, position = position_nudge(x = 0.2),  # Shift right for "GFT"
              trim = FALSE, alpha = 0.5) +
  geom_violin(data = subset(combined_data, dataset == "wide_nslag1_cor"),
              aes(x = sei_level, y = lag14_median, fill = dataset),
              width = 0.45, position = position_nudge(x = -0.2),  # Shift left for "IAS"
              trim = FALSE, alpha = 0.5) +  # Transparency
  geom_boxplot(data = subset(combined_data, dataset == "si_cor"),
               aes(x = sei_level, y = lag14_median),
               width = 0.08, position = position_nudge(x = 0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "GFT"
  geom_boxplot(data = subset(combined_data, dataset == "wide_nslag1_cor"),
               aes(x = sei_level, y = lag14_median),
               width = 0.08, position = position_nudge(x = -0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "IAS"
  labs(title = "Split Violin Plots of IAS and GFT",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0, 1.2), breaks = seq(0.0, 1.2, 0.2)) +
  scale_fill_manual(values = c("wide_nslag1_cor" = "red", "si_cor" = "blue")) +  # Custom colors for datasets
  mytheme  # Custom theme
dev.off()

result_low <- wilcox.test(wide_nslag1_cor$lag21_median[wide_nslag1_cor$sei_level == "low"], si_cor$lag21_median[si_cor$sei_level == "low"], alternative = "greater")
#print(result_low)
result_middle <- wilcox.test(wide_nslag1_cor$lag21_median[wide_nslag1_cor$sei_level == "middle"], si_cor$lag21_median[si_cor$sei_level == "middle"], alternative = "greater")
#print(result_middle)
result_high <- wilcox.test(wide_nslag1_cor$lag21_median[wide_nslag1_cor$sei_level == "high"], si_cor$lag21_median[si_cor$sei_level == "high"], alternative = "greater")
#print(result_high)

text_data <- data.frame(sei_level = c("low", "middle", "high"),
                        label = c(round(result_low$p.value, 3), round(result_middle$p.value,3), round(result_high$p.value,3)))

combined_data <- bind_rows(mutate(si_cor, dataset = "si_cor"),
                           mutate(wide_nslag1_cor, dataset = "wide_nslag1_cor"))

combined_data1 <- full_join(wide_nslag1_cor[,c("CODE","lag21_median","sei","sei_level")],
                            si_cor[,c("CODE","lag21_median")],
                            by = c("CODE" = "CODE"))
colnames(combined_data1) <- c("CODE","IAS","sei","sei_level","GFT")



# Creating a scatter plot of IAS vs GFT with color based on sei values
ggplot(combined_data1, aes(y = IAS, x = GFT, color = sei)) +
  geom_point(size = 4, alpha = 0.8) +  # Scatter plot points
  scale_color_gradient2(low = "#554578", mid = "#faebe5", high = "#831a21", 
                        midpoint = 0.5, name = "SEI Value") +  # Custom color gradient for SEI
  labs(title = "Scatter Plot of IAS vs. GFT with Custom SEI Color Gradient",
       x = "IAS",
       y = "GFT") +
  scale_x_continuous(limits = c(0.0, 1.0), breaks = seq(0.0, 1.0, 0.2)) +
  scale_y_continuous(limits = c(0.0, 1.0), breaks = seq(0.0, 1.0, 0.2)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black", size = 1) +  # y = x line
  mytheme  # A clean minimal theme


ggplot() +
  geom_point(combined_data1, mapping = aes(x = sei, y = IAS), size = 4, alpha = 0.8, color = "red") +  # Scatter plot points
  #geom_point(combined_data1, mapping = aes(x = 2-sei, y = GFT), size = 4, alpha = 0.8, color = "blue") +  # Scatter plot points
  geom_smooth(combined_data1, mapping = aes(x = sei, y = IAS), method = "glm",
              color = "red", alpha = 0.2, fill = "red") +
  labs(title = "Scatter Plot of IAS vs. GFT with Custom SEI Color Gradient",
       x = "SEI",
       y = "IAS") +
  scale_x_continuous(limits = c(0.0, 1.0), breaks = seq(0.0, 1.0, 0.2)) +
  scale_y_continuous(limits = c(0.25, 1.25), breaks = seq(0.25, 1.25, 0.25)) +
  mytheme  # A clean minimal theme


ggplot() +
  #geom_point(combined_data1, mapping = aes(x = sei, y = IAS), size = 4, alpha = 0.8, color = "red") +  # Scatter plot points
  geom_point(combined_data1, mapping = aes(x = sei, y = GFT), size = 4, alpha = 0.8, color = "blue") +  # Scatter plot points
  geom_smooth(combined_data1, mapping = aes(x = sei, y = GFT), method = "glm",
              color = "blue", alpha = 0.2, fill = "blue") +
  labs(title = "Scatter Plot of IAS vs. GFT with Custom SEI Color Gradient",
       x = "SEI",
       y = "GFT") +
  scale_x_continuous(limits = c(0.0, 1.0), breaks = seq(0.0, 1.0, 0.2)) +
  scale_y_continuous(limits = c(0.25, 1.25), breaks = seq(0.25, 1.25, 0.25)) +
  mytheme  # A clean minimal theme


ggplot(combined_data, aes(x = sei_level, y = lag21_median, color = dataset)) +
  # Scatter plot points with jitter for width distribution
  geom_point(position = position_jitter(width = 0.1), size = 4, alpha = 0.8) +
  
  # Mean and 95% CI for each dataset
  stat_summary(aes(group = dataset),
               fun.data = mean_cl_normal,  # Calculates mean and 95% CI
               geom = "errorbar",          # Adds error bars for 95% CI
               width = 0.1, position = position_dodge(0.9), 
               color = "black") +          # Error bars in black
  
  stat_summary(aes(group = dataset),
               fun = mean,                 # Calculate mean
               geom = "point",             # Adds a point for the mean
               size = 3, position = position_dodge(0.9), 
               color = "black") +          # Mean point in black
  
  # Labels
  labs(title = "",
       x = "SEI Level",
       y = "Correlation") +
  
  # Custom Y-axis limits and breaks
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.1)) +
  
  # Theme for the plot
  mytheme


ggplot() +
  geom_violin(combined_data, mapping = aes(x = sei_level, y = lag21_median, fill = dataset),
              trim = FALSE, alpha = 0.3) +
  geom_boxplot(combined_data, mapping = aes(x = sei_level, y = lag21_median, fill = dataset),
               width = 0.1, position = position_dodge(0.9)) +
  geom_text(data = text_data, mapping = aes(x = sei_level, y = label, label = label),
            vjust = -0.5, size = 4, y = c(1.1, 1.15, 1.05)) +
  labs(title = "",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0,1.2), breaks = seq(0.0,1.2,0.2)) +
  mytheme


pdf("D:/covid/data/figs/update/Fig covid lag21 window21-compare-5 box wilcox.pdf", width=6, height=6)
ggplot(combined_data, aes(x = sei_level, y = lag21_median, fill = dataset)) +
  geom_violin(data = subset(combined_data, dataset == "si_cor"),
              aes(x = sei_level, y = lag21_median, fill = dataset),
              width = 0.45, position = position_nudge(x = 0.2),  # Shift right for "GFT"
              trim = FALSE, alpha = 0.5) +
  geom_violin(data = subset(combined_data, dataset == "wide_nslag1_cor"),
              aes(x = sei_level, y = lag21_median, fill = dataset),
              width = 0.45, position = position_nudge(x = -0.2),  # Shift left for "IAS"
              trim = FALSE, alpha = 0.5) +  # Transparency
  geom_boxplot(data = subset(combined_data, dataset == "si_cor"),
               aes(x = sei_level, y = lag21_median),
               width = 0.08, position = position_nudge(x = 0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "GFT"
  geom_boxplot(data = subset(combined_data, dataset == "wide_nslag1_cor"),
               aes(x = sei_level, y = lag21_median),
               width = 0.08, position = position_nudge(x = -0.2), 
               outlier.shape = NA, alpha = 0.6) +  # Boxplot for "IAS"
  labs(title = "Split Violin Plots of IAS and GFT",
       x = "SEI Level",
       y = "Correlation") +
  scale_y_continuous(limits = c(0.0, 1.2), breaks = seq(0.0, 1.2, 0.2)) +
  scale_fill_manual(values = c("wide_nslag1_cor" = "red", "si_cor" = "blue")) +  # Custom colors for datasets
  mytheme  # Custom theme
dev.off()


###############################################################################################
extra_codes_in_A <- setdiff(si_cor$CODE, wide_nslag1_cor$CODE)
extra_in_A <- si_cor[si_cor$CODE %in% extra_codes_in_A, ]
print(extra_in_A[1])

si_cor <- si_cor[si_cor$CODE != 231200,]

lag3_si_nslag <- bind_cols(si_cor[,c("CODE","lag3_median")], wide_nslag1_cor[,c("lag3_median","sei")])
colnames(lag3_si_nslag) <- c("CODE","si","nslag","sei")
lag7_si_nslag <- bind_cols(si_cor[,c("CODE","lag7_median")], wide_nslag1_cor[,c("lag7_median","sei")])
colnames(lag7_si_nslag) <- c("CODE","si","nslag","sei")
lag14_si_nslag <- bind_cols(si_cor[,c("CODE","lag14_median")], wide_nslag1_cor[,c("lag14_median","sei")])
colnames(lag14_si_nslag) <- c("CODE","si","nslag","sei")
lag21_si_nslag <- bind_cols(si_cor[,c("CODE","lag21_median")], wide_nslag1_cor[,c("lag21_median","sei")])
colnames(lag21_si_nslag) <- c("CODE","si","nslag","sei")

lag3_ratio <- data.frame(
  CODE = lag3_si_nslag$CODE,
  sei = lag3_si_nslag$sei,
  nslag_si = lag3_si_nslag$nslag / lag3_si_nslag$si
)
lag7_ratio <- data.frame(
  CODE = lag7_si_nslag$CODE,
  sei = lag7_si_nslag$sei,
  nslag_si = lag7_si_nslag$nslag / lag7_si_nslag$si
)
lag14_ratio <- data.frame(
  CODE = lag14_si_nslag$CODE,
  sei = lag14_si_nslag$sei,
  nslag_si = lag14_si_nslag$nslag / lag14_si_nslag$si
)
lag21_ratio <- data.frame(
  CODE = lag21_si_nslag$CODE,
  sei = lag21_si_nslag$sei,
  nslag_si = lag21_si_nslag$nslag / lag21_si_nslag$si
)

lag3_ratio <- lag3_ratio[lag3_ratio$CODE != 231200,]
lag7_ratio <- lag7_ratio[lag7_ratio$CODE != 231200,]
lag14_ratio <- lag14_ratio[lag14_ratio$CODE != 231200,]
lag21_ratio <- lag21_ratio[lag21_ratio$CODE != 231200,]

pdf("D:/covid/data/figs/update/Fig covid lag3 ratio line window21-nslag-si-5.pdf", width=6, height=6)
ggplot() +
  geom_point(data = lag3_ratio, 
             mapping = aes(x = sei, y = nslag_si, 
                           color = ifelse(nslag_si > 1, "deep red", "deep blue")),
             size = 5, alpha = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey", lwd = 1) +
  geom_vline(xintercept = 0.67, linetype = "dashed", color = "grey", lwd = 1) +
  labs(x = "Socio-economic index (SEI)", y = "Performance") +
  scale_color_manual(values = c("deep red" = "#ec1c24", "deep blue" = "#0066b2")) +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag7 ratio line window21-nslag-si-5.pdf", width=6, height=6)
ggplot() +
  geom_point(data = lag7_ratio, 
             mapping = aes(x = sei, y = nslag_si, 
                           color = ifelse(nslag_si > 1, "deep red", "deep blue")),
             size = 5, alpha = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey", lwd = 1) +
  geom_vline(xintercept = 0.67, linetype = "dashed", color = "grey", lwd = 1) +
  labs(x = "Socio-economic index (SEI)", y = "Performance") +
  scale_color_manual(values = c("deep red" = "#ec1c24", "deep blue" = "#0066b2")) +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag14 ratio line window21-nslag-si-5.pdf", width=6, height=6)
ggplot() +
  geom_point(data = lag14_ratio, 
             mapping = aes(x = sei, y = nslag_si, 
                           color = ifelse(nslag_si > 1, "deep red", "deep blue")),
             size = 5, alpha = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey", lwd = 1) +
  geom_vline(xintercept = 0.67, linetype = "dashed", color = "grey", lwd = 1) +
  labs(x = "Socio-economic index (SEI)", y = "Performance") +
  scale_color_manual(values = c("deep red" = "#ec1c24", "deep blue" = "#0066b2")) +
  mytheme
dev.off()

pdf("D:/covid/data/figs/update/Fig covid lag21 ratio line window21-nslag-si-5.pdf", width=6, height=6)
ggplot() +
  geom_point(data = lag21_ratio, 
             mapping = aes(x = sei, y = nslag_si, 
                           color = ifelse(nslag_si > 1, "deep red", "deep blue")),
             size = 5, alpha = 0.6) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "grey", lwd = 1) +
  geom_vline(xintercept = 0.67, linetype = "dashed", color = "grey", lwd = 1) +
  labs(x = "Socio-economic index (SEI)", y = "Performance") +
  scale_color_manual(values = c("deep red" = "#ec1c24", "deep blue" = "#0066b2")) +
  mytheme
dev.off()


##########################################################################################
ggplot(nslag1_cor, aes(x = sei, color = as.factor(model_lag), y = cor_mean)) +
  geom_point(size = 2.5) +
  geom_smooth(method = "lm", alpha = 0.1, lwd = 1.5) +
  labs(x = "socio-economic index (SEI)", y = "Correlation") +
  #scale_y_continuous(limits = c(0.35,1.05), breaks = seq(0.4,1,0.2)) +
  scale_x_continuous(limits = c(0,1), breaks = seq(0,1,0.1)) +
  mytheme

