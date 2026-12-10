# Run 01_data_prepare.R before this script.
# Run this script before 05_alltime_noise_signal_heatmap.R.

library(dendextend)
library(factoextra)
library(cluster)

baidu_data <- data[,c("CODE","date","covid")]
baidu_data <- baidu_data[order(baidu_data$CODE,baidu_data$date,decreasing = F),]

baidu_data_sei <- full_join(baidu_data, sei_values, by = c("CODE" = "CODE"))
baidu_data_sei <- baidu_data_sei[!is.na(baidu_data_sei$date),]
baidu_data_sei$sei <- (baidu_data_sei$sei - min(baidu_data_sei$sei)) / (max(baidu_data_sei$sei) - min(baidu_data_sei$sei))
baidu_data_sei <- baidu_data_sei[order(baidu_data_sei$CODE,baidu_data_sei$date,decreasing = F),]
baidu_data_sei$sei_group <- cut(baidu_data_sei$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
baidu_data_sei <- baidu_data_sei[,-c(4,5,6)]

baidu_data_sei$CODE <- paste(baidu_data_sei$CODE, baidu_data_sei$sei_group, sep = "_")

baidu_data_seit <- spread(baidu_data_sei[,1:3],key = "date",value = "covid")

rownames(baidu_data_seit) <- baidu_data_seit$CODE

# 提取时间序列数据
time_series_data <- baidu_data_seit[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix <- dist(time_series_data)



#define linkage methods
m <- c( "average", "single", "complete", "ward")
names(m) <- c( "average", "single", "complete", "ward")

#function to compute agglomerative coefficient
ac <- function(x) {
  agnes(distance_matrix, method = x)$ac
}

#calculate agglomerative coefficient for each clustering linkage method
sapply(m, ac)





# 进行层次聚类
hierarchical_cluster <- hclust(distance_matrix, method = "ward.D")

# 绘制树状图
dend <- fviz_dend(hierarchical_cluster)

pdf("D:/covid/data/figs/update/allcluster.pdf", width=36, height=24)
plot(dend)
dev.off()


# 保存 CODE 列
codes <- rownames(baidu_data_seit)

# 移除 CODE 列
mat_subset <- baidu_data_seit[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(baidu_data_seit)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/allcluster_scaled.pdf", width=36, height=24)
plot(dend_scaled)
dev.off()


###################################################################################################################
phase_baidu_data <-  data[,c("CODE","date","covid","cases")]
# Identify noise and signal within runs of at least 3 consecutive calendar days.
phase_baidu_data$date <- as.Date(phase_baidu_data$date)
noise_index <- rep(FALSE, nrow(phase_baidu_data))
signal_index <- rep(FALSE, nrow(phase_baidu_data))
min_consecutive_count <- 3
for (i in unique(phase_baidu_data$CODE[!is.na(phase_baidu_data$CODE)])) {
  index <- which(phase_baidu_data$CODE == i)
  index <- index[order(phase_baidu_data$date[index])]
  data_n <- phase_baidu_data[index, ]
  consecutive_noise <- 0
  consecutive_signal <- 0
  for (j in seq_len(nrow(data_n))) {
    if (j > 1) {
      if (is.na(data_n$date[j]) || is.na(data_n$date[j - 1]) ||
          as.integer(data_n$date[j] - data_n$date[j - 1]) != 1) {
        consecutive_noise <- 0
        consecutive_signal <- 0
      }
    }
    if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] == 0) {
      consecutive_noise <- consecutive_noise + 1
    } else {
      consecutive_noise <- 0
    }
    if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] > 0) {
      consecutive_signal <- consecutive_signal + 1
    } else {
      consecutive_signal <- 0
    }
    if (consecutive_noise >= min_consecutive_count) {
      noise_index[index[(j - min_consecutive_count + 1):j]] <- TRUE
    }
    if (consecutive_signal >= min_consecutive_count) {
      signal_index[index[(j - min_consecutive_count + 1):j]] <- TRUE
    }
  }
}
noise_baidu_data <- phase_baidu_data
signal_baidu_data <- phase_baidu_data

# Zero masking for clustering; retain genuinely missing observations as NA.
valid_case <- !is.na(phase_baidu_data$CODE) & !is.na(phase_baidu_data$date) &
  is.finite(phase_baidu_data$cases) & phase_baidu_data$cases >= 0
noise_baidu_data$covid[!valid_case] <- NA
signal_baidu_data$covid[!valid_case] <- NA
noise_baidu_data$covid[valid_case & !noise_index & !is.na(noise_baidu_data$covid)] <- 0
signal_baidu_data$covid[valid_case & !signal_index & !is.na(signal_baidu_data$covid)] <- 0

noise_baidu_data <- noise_baidu_data[,c("CODE","date","covid")]
signal_baidu_data <- signal_baidu_data[,c("CODE","date","covid")]

noise_baidu_data <- noise_baidu_data[order(noise_baidu_data$CODE,noise_baidu_data$date,decreasing = F),]

noise_baidu_data_sei <- full_join(noise_baidu_data, sei_values, by = c("CODE" = "CODE"))
noise_baidu_data_sei <- noise_baidu_data_sei[!is.na(noise_baidu_data_sei$date),]
noise_baidu_data_sei$sei <- (noise_baidu_data_sei$sei - min(noise_baidu_data_sei$sei)) / (max(noise_baidu_data_sei$sei) - min(noise_baidu_data_sei$sei))
noise_baidu_data_sei <- noise_baidu_data_sei[order(noise_baidu_data_sei$CODE,noise_baidu_data_sei$date,decreasing = F),]
noise_baidu_data_sei$sei_group <- cut(noise_baidu_data_sei$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
noise_baidu_data_sei <- noise_baidu_data_sei[,-c(4,5,6)]

noise_baidu_data_sei$CODE <- paste(noise_baidu_data_sei$CODE, noise_baidu_data_sei$sei_group, sep = "_")

noise_baidu_data_sei_t <- spread(noise_baidu_data_sei[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_t) <- noise_baidu_data_sei_t$CODE
# 提取时间序列数据
noise_time_series_data <- noise_baidu_data_sei_t[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
noise_distance_matrix <- dist(noise_time_series_data)

# 进行层次聚类
noise_hierarchical_cluster <- hclust(noise_distance_matrix, method = "ward.D")

# 绘制树状图
noise_dend <- fviz_dend(noise_hierarchical_cluster)

pdf("D:/covid/data/figs/update/noise_hierarchical_cluster.pdf", width=36, height=24)
plot(noise_dend)
dev.off()

signal_baidu_data <- signal_baidu_data[order(signal_baidu_data$CODE,signal_baidu_data$date,decreasing = F),]

signal_baidu_data_sei <- full_join(signal_baidu_data, sei_values, by = c("CODE" = "CODE"))
signal_baidu_data_sei <- signal_baidu_data_sei[!is.na(signal_baidu_data_sei$date),]
signal_baidu_data_sei$sei <- (signal_baidu_data_sei$sei - min(signal_baidu_data_sei$sei)) / (max(signal_baidu_data_sei$sei) - min(signal_baidu_data_sei$sei))
signal_baidu_data_sei <- signal_baidu_data_sei[order(signal_baidu_data_sei$CODE,signal_baidu_data_sei$date,decreasing = F),]
signal_baidu_data_sei$sei_group <- cut(signal_baidu_data_sei$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
signal_baidu_data_sei <- signal_baidu_data_sei[,-c(4,5,6)]

signal_baidu_data_sei$CODE <- paste(signal_baidu_data_sei$CODE, signal_baidu_data_sei$sei_group, sep = "_")

signal_baidu_data_sei_t <- spread(signal_baidu_data_sei[,1:3],key = "date",value = "covid")

rownames(signal_baidu_data_sei_t) <- signal_baidu_data_sei_t$CODE
# 提取时间序列数据
signal_time_series_data <- signal_baidu_data_sei_t[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
signal_distance_matrix <- dist(signal_time_series_data)

# 进行层次聚类
signal_hierarchical_cluster <- hclust(signal_distance_matrix, method = "ward.D")

# 绘制树状图
signal_dend <- fviz_dend(signal_hierarchical_cluster)

pdf("D:/covid/data/figs/update/signal_hierarchical_cluster.pdf", width=36, height=24)
plot(signal_dend)
dev.off()

#################################################################################################################
# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled.pdf", width=36, height=24)
plot(dend_scaled)
dev.off()



nonzero_rows <- signal_time_series_data[rowSums(signal_time_series_data != 0, na.rm = TRUE) > 0, ]

# 保存 CODE 列
codes <- rownames(nonzero_rows)

# 移除 CODE 列
mat_subset <- nonzero_rows

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(signal_baidu_data_sei_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/signal_cluster_scaled.pdf", width=36, height=24)
plot(dend_scaled)
dev.off()

#########################################################################################
mean_noise_baidu_sei <- noise_baidu_data_sei[,c(2:4)] %>%
  group_by(date,sei_group) %>%
  summarise(covid = mean(covid,na.rm = TRUE))

mean_noise_baidu_seit <- spread(mean_noise_baidu_sei,key = "date",value = "covid")

rownames(mean_noise_baidu_seit) <- mean_noise_baidu_seit$sei_group

# 保存 CODE 列
codes <- rownames(mean_noise_baidu_seit)

# 移除 CODE 列
mat_subset <- mean_noise_baidu_seit[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(mean_noise_baidu_seit)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled, k = 5, rect = FALSE, k_colors = "uchicago")

pdf("D:/covid/data/figs/update/mean-sei-cluster-noise.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()


set.seed(123)
noise_baidu_data_test <- noise_baidu_data
noise_baidu_data_test <- noise_baidu_data_test %>%
  group_by(CODE) %>%
  mutate(sei = runif(1,0,1))
noise_baidu_data_test <- noise_baidu_data_test[order(noise_baidu_data_test$CODE,noise_baidu_data_test$date,decreasing = F),]
noise_baidu_data_test$sei_group <- cut(noise_baidu_data_test$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
noise_baidu_data_test <- noise_baidu_data_test[,-c(4)]
noise_baidu_data_test$CODE <- paste(noise_baidu_data_test$CODE, noise_baidu_data_test$sei_group, sep = "_")

mean_noise_baidu_sei_test <- noise_baidu_data_test[,c(2:4)] %>%
  group_by(date,sei_group) %>%
  summarise(covid = mean(covid,na.rm = TRUE))

mean_noise_baidu_seit_test <- spread(mean_noise_baidu_sei_test,key = "date",value = "covid")

rownames(mean_noise_baidu_seit_test) <- mean_noise_baidu_seit_test$sei_group

# 保存 CODE 列
codes <- rownames(mean_noise_baidu_seit_test)

# 移除 CODE 列
mat_subset <- mean_noise_baidu_seit_test[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(mean_noise_baidu_seit_test)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled, k = 5, rect = FALSE, k_colors = "uchicago")

pdf("D:/covid/data/figs/update/mean-sei-cluster-noise-test.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()



mean_signal_baidu_sei <- signal_baidu_data_sei[,c(2:4)] %>%
  group_by(date,sei_group) %>%
  summarise(covid = mean(covid,na.rm = TRUE))

mean_signal_baidu_seit <- spread(mean_signal_baidu_sei,key = "date",value = "covid")

rownames(mean_signal_baidu_seit) <- mean_signal_baidu_seit$sei_group

# 保存 CODE 列
codes <- rownames(mean_signal_baidu_seit)

# 移除 CODE 列
mat_subset <- mean_signal_baidu_seit[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(mean_signal_baidu_seit)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled, k = 5, rect = FALSE, k_colors = "uchicago")

pdf("D:/covid/data/figs/update/mean-sei-cluster-signal.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()


set.seed(124)
signal_baidu_data_test <- signal_baidu_data
signal_baidu_data_test <- signal_baidu_data_test %>%
  group_by(CODE) %>%
  mutate(sei = runif(1,0,1))
signal_baidu_data_test <- signal_baidu_data_test[order(signal_baidu_data_test$CODE,signal_baidu_data_test$date,decreasing = F),]
signal_baidu_data_test$sei_group <- cut(signal_baidu_data_test$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
signal_baidu_data_test <- signal_baidu_data_test[,-c(4)]
signal_baidu_data_test$CODE <- paste(signal_baidu_data_test$CODE, signal_baidu_data_test$sei_group, sep = "_")

mean_signal_baidu_sei_test <- signal_baidu_data_test[,c(2:4)] %>%
  group_by(date,sei_group) %>%
  summarise(covid = mean(covid,na.rm = TRUE))

mean_signal_baidu_seit_test <- spread(mean_signal_baidu_sei_test,key = "date",value = "covid")

rownames(mean_signal_baidu_seit_test) <- mean_signal_baidu_seit_test$sei_group

# 保存 CODE 列
codes <- rownames(mean_signal_baidu_seit_test)

# 移除 CODE 列
mat_subset <- mean_signal_baidu_seit_test[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(mean_signal_baidu_seit_test)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled, k = 5, rect = FALSE, k_colors = "uchicago")

pdf("D:/covid/data/figs/update/mean-sei-cluster-signal-test.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

#################################################################################################################
phase_baidu_data_sei <- full_join(phase_baidu_data, sei_values, by = c("CODE" = "CODE"))
phase_baidu_data_sei <- phase_baidu_data_sei[!is.na(phase_baidu_data_sei$date),]
phase_baidu_data_sei$sei <- (phase_baidu_data_sei$sei - min(phase_baidu_data_sei$sei)) / (max(phase_baidu_data_sei$sei) - min(phase_baidu_data_sei$sei))
phase_baidu_data_sei <- phase_baidu_data_sei[order(phase_baidu_data_sei$CODE,phase_baidu_data_sei$date,decreasing = F),]
phase_baidu_data_sei$sei_group <- cut(phase_baidu_data_sei$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
phase_baidu_data_sei <- phase_baidu_data_sei[,-c(4,5,6)]

mean_baidu_sei <- phase_baidu_data_sei[,c(2:3,5)] %>%
  group_by(date,sei_group) %>%
  summarise(covid = mean(covid,na.rm = TRUE))

mean_baidu_seit <- spread(mean_baidu_sei,key = "date",value = "covid")

rownames(mean_baidu_seit) <- mean_baidu_seit$sei_group

# 保存 CODE 列
codes <- rownames(mean_baidu_seit)

# 移除 CODE 列
mat_subset <- mean_baidu_seit[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(mean_baidu_seit)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled, k = 5, rect = FALSE, k_colors = "uchicago")

pdf("D:/covid/data/figs/update/mean-sei-cluster-all.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()


set.seed(125)
baidu_data_test <- phase_baidu_data_sei
baidu_data_test <- phase_baidu_data_sei %>%
  group_by(CODE) %>%
  mutate(sei = runif(1,0,1))
baidu_data_test <- baidu_data_test[order(baidu_data_test$CODE,baidu_data_test$date,decreasing = F),]
baidu_data_test$sei_group <- cut(baidu_data_test$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)

mean_baidu_data_test <- baidu_data_test[,c(2:3,5)] %>%
  group_by(date,sei_group) %>%
  summarise(covid = mean(covid,na.rm = TRUE))

mean_baidu_data_testt <- spread(mean_baidu_data_test,key = "date",value = "covid")

rownames(mean_baidu_data_testt) <- mean_baidu_data_testt$sei_group

# 保存 CODE 列
codes <- rownames(mean_baidu_data_testt)

# 移除 CODE 列
mat_subset <- mean_baidu_data_testt[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(mean_baidu_data_testt)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled, k = 5, rect = FALSE, k_colors = "uchicago")

pdf("D:/covid/data/figs/update/mean-sei-cluster-all-test.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()



#################################################################################################################
phase_baidu_data <-  data[,c("CODE","date","covid","cases")]
# Identify noise and signal within runs of at least 3 consecutive calendar days.
phase_baidu_data$date <- as.Date(phase_baidu_data$date)
noise_index <- rep(FALSE, nrow(phase_baidu_data))
signal_index <- rep(FALSE, nrow(phase_baidu_data))
min_consecutive_count <- 3
for (i in unique(phase_baidu_data$CODE[!is.na(phase_baidu_data$CODE)])) {
  index <- which(phase_baidu_data$CODE == i)
  index <- index[order(phase_baidu_data$date[index])]
  data_n <- phase_baidu_data[index, ]
  consecutive_noise <- 0
  consecutive_signal <- 0
  for (j in seq_len(nrow(data_n))) {
    if (j > 1) {
      if (is.na(data_n$date[j]) || is.na(data_n$date[j - 1]) ||
          as.integer(data_n$date[j] - data_n$date[j - 1]) != 1) {
        consecutive_noise <- 0
        consecutive_signal <- 0
      }
    }
    if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] == 0) {
      consecutive_noise <- consecutive_noise + 1
    } else {
      consecutive_noise <- 0
    }
    if (!is.na(data_n$date[j]) && !is.na(data_n$cases[j]) && data_n$cases[j] > 0) {
      consecutive_signal <- consecutive_signal + 1
    } else {
      consecutive_signal <- 0
    }
    if (consecutive_noise >= min_consecutive_count) {
      noise_index[index[(j - min_consecutive_count + 1):j]] <- TRUE
    }
    if (consecutive_signal >= min_consecutive_count) {
      signal_index[index[(j - min_consecutive_count + 1):j]] <- TRUE
    }
  }
}
noise_baidu_data <- phase_baidu_data
signal_baidu_data <- phase_baidu_data

# Zero masking for clustering; retain genuinely missing observations as NA.
valid_case <- !is.na(phase_baidu_data$CODE) & !is.na(phase_baidu_data$date) &
  is.finite(phase_baidu_data$cases) & phase_baidu_data$cases >= 0
noise_baidu_data$covid[!valid_case] <- NA
signal_baidu_data$covid[!valid_case] <- NA
noise_baidu_data$covid[valid_case & !noise_index & !is.na(noise_baidu_data$covid)] <- 0
signal_baidu_data$covid[valid_case & !signal_index & !is.na(signal_baidu_data$covid)] <- 0

noise_baidu_data <- noise_baidu_data[,c("CODE","date","covid")]
signal_baidu_data <- signal_baidu_data[,c("CODE","date","covid")]

noise_baidu_data <- noise_baidu_data[order(noise_baidu_data$CODE,noise_baidu_data$date,decreasing = F),]
signal_baidu_data <- signal_baidu_data[order(signal_baidu_data$CODE,signal_baidu_data$date,decreasing = F),]

noise_baidu_data_sei <- full_join(noise_baidu_data, sei_values, by = c("CODE" = "CODE"))
noise_baidu_data_sei <- noise_baidu_data_sei[!is.na(noise_baidu_data_sei$date),]
noise_baidu_data_sei$sei <- (noise_baidu_data_sei$sei - min(noise_baidu_data_sei$sei)) / (max(noise_baidu_data_sei$sei) - min(noise_baidu_data_sei$sei))
noise_baidu_data_sei <- noise_baidu_data_sei[order(noise_baidu_data_sei$CODE,noise_baidu_data_sei$date,decreasing = F),]
noise_baidu_data_sei$sei_group <- cut(noise_baidu_data_sei$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
noise_baidu_data_sei <- noise_baidu_data_sei[,-c(4,5,6)]

signal_baidu_data_sei <- full_join(signal_baidu_data, sei_values, by = c("CODE" = "CODE"))
signal_baidu_data_sei <- signal_baidu_data_sei[!is.na(signal_baidu_data_sei$date),]
signal_baidu_data_sei$sei <- (signal_baidu_data_sei$sei - min(signal_baidu_data_sei$sei)) / (max(signal_baidu_data_sei$sei) - min(signal_baidu_data_sei$sei))
signal_baidu_data_sei <- signal_baidu_data_sei[order(signal_baidu_data_sei$CODE,signal_baidu_data_sei$date,decreasing = F),]
signal_baidu_data_sei$sei_group <- cut(signal_baidu_data_sei$sei, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
signal_baidu_data_sei <- signal_baidu_data_sei[,-c(4,5,6)]

noise_baidu_data_sei_level1 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "[0,0.1]" , ]
noise_baidu_data_sei_level2 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.1,0.2]" , ]
noise_baidu_data_sei_level3 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.2,0.3]" , ]
noise_baidu_data_sei_level4 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.3,0.4]" , ]
noise_baidu_data_sei_level5 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.4,0.5]" , ]
noise_baidu_data_sei_level6 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.5,0.6]" , ]
noise_baidu_data_sei_level7 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.6,0.7]" , ]
noise_baidu_data_sei_level8 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.7,0.8]" , ]
noise_baidu_data_sei_level9 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.8,0.9]" , ]
noise_baidu_data_sei_level10 <- noise_baidu_data_sei[noise_baidu_data_sei$sei_group == "(0.9,1]" , ]

signal_baidu_data_sei_level1 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "[0,0.1]" , ]
signal_baidu_data_sei_level2 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.1,0.2]" , ]
signal_baidu_data_sei_level3 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.2,0.3]" , ]
signal_baidu_data_sei_level4 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.3,0.4]" , ]
signal_baidu_data_sei_level5 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.4,0.5]" , ]
signal_baidu_data_sei_level6 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.5,0.6]" , ]
signal_baidu_data_sei_level7 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.6,0.7]" , ]
signal_baidu_data_sei_level8 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.7,0.8]" , ]
signal_baidu_data_sei_level9 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.8,0.9]" , ]
signal_baidu_data_sei_level10 <- signal_baidu_data_sei[signal_baidu_data_sei$sei_group == "(0.9,1]" , ]

##1###############################################################################################################
noise_baidu_data_sei_level1_t <- spread(noise_baidu_data_sei_level1[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level1_t) <- noise_baidu_data_sei_level1_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level1_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level1_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level1_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level1.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level1_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]
##2###############################################################################################################
noise_baidu_data_sei_level2_t <- spread(noise_baidu_data_sei_level2[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level2_t) <- noise_baidu_data_sei_level2_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level2_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level2_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level2_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level2.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level2_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]
##3###############################################################################################################
noise_baidu_data_sei_level3_t <- spread(noise_baidu_data_sei_level3[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level3_t) <- noise_baidu_data_sei_level3_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level3_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level3_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level3_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level3.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level3_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]
##4###############################################################################################################
noise_baidu_data_sei_level4_t <- spread(noise_baidu_data_sei_level4[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level4_t) <- noise_baidu_data_sei_level4_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level4_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level4_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level4_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level4.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level4_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]

#################################################################################################################
noise_baidu_data_sei_level5_t <- spread(noise_baidu_data_sei_level5[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level5_t) <- noise_baidu_data_sei_level5_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level5_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level5_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level5_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level5.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level5_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]

#################################################################################################################
noise_baidu_data_sei_level6_t <- spread(noise_baidu_data_sei_level6[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level6_t) <- noise_baidu_data_sei_level6_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level6_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level6_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level6_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level6.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level6_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]

#################################################################################################################
noise_baidu_data_sei_level7_t <- spread(noise_baidu_data_sei_level7[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level7_t) <- noise_baidu_data_sei_level7_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level7_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level7_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level7_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level7.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level7_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]

#################################################################################################################
noise_baidu_data_sei_level8_t <- spread(noise_baidu_data_sei_level8[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level8_t) <- noise_baidu_data_sei_level8_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level8_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level8_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level8_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level8.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level8_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]

#################################################################################################################
noise_baidu_data_sei_level9_t <- spread(noise_baidu_data_sei_level9[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level9_t) <- noise_baidu_data_sei_level9_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level9_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level9_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level9_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level9.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level9_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]

#################################################################################################################
noise_baidu_data_sei_level10_t <- spread(noise_baidu_data_sei_level10[,1:3],key = "date",value = "covid")

rownames(noise_baidu_data_sei_level10_t) <- noise_baidu_data_sei_level10_t$CODE

# 保存 CODE 列
codes <- rownames(noise_baidu_data_sei_level10_t)

# 移除 CODE 列
mat_subset <- noise_baidu_data_sei_level10_t[,-1]

# 对每一行进行标准化
mat_scaled <- t(apply(mat_subset, 1, scale))

# 将标准化后的数据和 CODE 列重新组合
mat_scaled <- cbind(codes, mat_scaled)

colnames(mat_scaled) <- colnames(noise_baidu_data_sei_level10_t)

time_series_data_scaled <- mat_scaled[, -1]  # 假设第一列是城市标识符

# 计算相似度矩阵
distance_matrix_scaled <- dist(time_series_data_scaled)

# 进行层次聚类
hierarchical_cluster_scaled <- hclust(distance_matrix_scaled, method = "ward.D")

# 绘制树状图
dend_scaled <- fviz_dend(hierarchical_cluster_scaled)

pdf("D:/covid/data/figs/update/noise_cluster_scaled_level10.pdf", width=6, height=6)
plot(dend_scaled)
dev.off()

level10_noise <- hierarchical_cluster_scaled$labels[hierarchical_cluster_scaled$order]

level_noise <- c(level1_noise,level2_noise,level3_noise,level4_noise,level5_noise,
                 level6_noise,level7_noise,level8_noise,level9_noise,level10_noise)
level_noise <- data.frame(level_noise)
