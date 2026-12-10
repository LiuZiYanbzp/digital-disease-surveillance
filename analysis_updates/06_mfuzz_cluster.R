# Fuzzy C-means clustering (Mfuzz) and spatial autocorrelation analysis.

Sys.setlocale("LC_TIME","english")
library(showtext)

showtext_auto()
font_add("ArialN","arial.ttf")
font_families()

source("D:/covid/data/analyse/code/01_data_prepare.R")

cases_original <- data$cases
data$cases <- data$cases/data$InternetRate
library(reshape2)
# Mfuzz包的安装方式为：BiocManager::install("Mfuzz")
library(Mfuzz)

# 读取时间序列分析数据文件
df <- dcast(data[,c("CODE","date","cases")],CODE~date)
rownames(df) <- df[,1]
df <- df[,-1]
df[is.na(df)] <- 0
# 构建对象，填补缺失值，标准化等
dm <- data.matrix(df)                   # 数据框转换为矩阵
ESet <- new("ExpressionSet",exprs = dm) # 构建对象
ESet <- filter.NA(ESet, thres=0.25)     # 过滤缺失值超过“25%”的基因
ESet <- fill.NA(ESet,mode="knn")        # knn算法填补缺失值
ESet <- filter.std(ESet,min.std=0)      # 根据标准差去除样本间差异太小的基因
gene.s <- standardise(ESet)             # 标准化
exprs(gene.s)                           # 查看处理后的数据

# 聚类
c <- 5                 # 设置聚类个数
m <- mestimate(gene.s) # 评估出最佳的m值
set.seed(123456789)         # 设置随机种子，防止每次聚类的结果都不一样，无法复现
cl <- mfuzz(gene.s, c = c, m = m)
cl                     # 查看每个基因聚到哪个类当中
cl$size                # 查看每个cluster中的基因个数
cl$membership          # 查看基因和cluster之间的membership。如果两个基因对于一个特定的cluster都有高的membership score，那么他们通常来说表达模式是相似的

# 绘图
mfuzz.plot(
  gene.s,
  cl,
  mfrow=c(2,3),# 图形排列方式，2行3列
  new.window= FALSE) # 是否在新窗口打开

gene_cluster <- as.data.frame(cbind(cl$cluster, cl$membership))
gene_cluster$CODE <- rownames(gene_cluster)
colnames(gene_cluster)[1] <- "cluster"

city_cases <- data %>%
  group_by(CODE) %>%
  summarise(cases = mean(cases,na.rm = TRUE))
city_cases$CODE <- as.character(city_cases$CODE)
city_cases <- full_join(city_cases,gene_cluster,by = c("CODE"="CODE"))
cluster_city_cases <- city_cases %>%
  group_by(cluster) %>%
  summarise(cases = mean(cases,na.rm = TRUE))
gene_cluster$cluster_1[gene_cluster$cluster==1] <- 1
gene_cluster$cluster_1[gene_cluster$cluster==5] <- 2
gene_cluster$cluster_1[gene_cluster$cluster==3] <- 3
gene_cluster$cluster_1[gene_cluster$cluster==4] <- 4
gene_cluster$cluster_1[gene_cluster$cluster==2] <- 5

map <- read_sf("D:/covid/data/shp/市.shp")
# dim(map)

# Create adjacency matrix
sf_use_s2(FALSE)
nb.map <- poly2nb(as_Spatial(map$geometry))
g.file <- "D:/covid/data/figs/map.graph"
if (!file.exists(g.file)) nb2INLA(g.file, nb.map)
map$市代码 <- as.character(map$市代码)

gene_cluster_1 <- full_join(map, gene_cluster, by = c("市代码" = "CODE"))

library(scales)

# 创建一个离散的颜色向量
colors <- c("1" = "#ffcf48", "2" = "#f9a826", "3" = "#e97f02",
            "4" = "#bd1550", "5" = "#490a3d")

# 绘制图表
pdf("D:/covid/data/figs/update/Fig spatiotemporal pattern of daily COVID-19 incidence.pdf", width=5, height=6)
ggplot(gene_cluster_1) + 
  geom_sf(aes(fill = as.factor(cluster_1)), lwd = 0) +
  scale_fill_manual(values = colors, na.value = "#f3f2f2") +
  labs(fill = "spatiotemporal pattern of daily COVID-19 cases") + 
  theme_void() +
  guides(fill = guide_legend(title = "Legend Title"))
dev.off()


# 读取时间序列分析数据文件
df <- dcast(data[,c("CODE","date","covid")],CODE~date)
rownames(df) <- df[,1]
df <- df[,-1]

# 构建对象，填补缺失值，标准化等
dm <- data.matrix(df)                   # 数据框转换为矩阵
ESet <- new("ExpressionSet",exprs = dm) # 构建对象
ESet <- filter.NA(ESet, thres=0.25)     # 过滤缺失值超过“25%”的基因
ESet <- fill.NA(ESet,mode="knn")        # knn算法填补缺失值
ESet <- filter.std(ESet,min.std=0)      # 根据标准差去除样本间差异太小的基因
gene.s <- standardise(ESet)             # 标准化
exprs(gene.s)                           # 查看处理后的数据

# 聚类
c <- 5                 # 设置聚类个数
m <- mestimate(gene.s) # 评估出最佳的m值
set.seed(123456789)         # 设置随机种子，防止每次聚类的结果都不一样，无法复现
cl <- mfuzz(gene.s, c = c, m = m)
cl                     # 查看每个基因聚到哪个类当中
cl$size                # 查看每个cluster中的基因个数
cl$membership          # 查看基因和cluster之间的membership。如果两个基因对于一个特定的cluster都有高的membership score，那么他们通常来说表达模式是相似的

# 绘图
mfuzz.plot(
  gene.s,
  cl,
  mfrow=c(2,3),# 图形排列方式，2行3列
  new.window= FALSE) # 是否在新窗口打开

gene_cluster <- as.data.frame(cbind(cl$cluster, cl$membership))
gene_cluster$CODE <- rownames(gene_cluster)
colnames(gene_cluster)[1] <- "cluster"

city_covid <- data %>%
  group_by(CODE) %>%
  summarise(covid = mean(covid,na.rm = TRUE))
city_covid$CODE <- as.character(city_covid$CODE)
city_covid <- full_join(city_covid,gene_cluster,by = c("CODE"="CODE"))
cluster_city_covid <- city_covid %>%
  group_by(cluster) %>%
  summarise(covid = mean(covid,na.rm = TRUE))
gene_cluster$cluster_1[gene_cluster$cluster==1] <- 1
gene_cluster$cluster_1[gene_cluster$cluster==5] <- 2
gene_cluster$cluster_1[gene_cluster$cluster==2] <- 3
gene_cluster$cluster_1[gene_cluster$cluster==3] <- 4
gene_cluster$cluster_1[gene_cluster$cluster==4] <- 5

gene_cluster_1 <- full_join(map, gene_cluster, by = c("市代码" = "CODE"))

# 绘制图表
pdf("D:/covid/data/figs/update/Fig spatiotemporal pattern of covid.pdf", width=5, height=6)
ggplot(gene_cluster_1) + 
  geom_sf(aes(fill = as.factor(cluster_1)), lwd = 0) +
  scale_fill_manual(values = colors, na.value = "#f3f2f2") +
  labs(fill = "spatiotemporal pattern of search query indexes (keyword: COVID-19)") + 
  theme_void() +
  guides(fill = guide_legend(title = "Legend Title"))
dev.off()





# 读取时间序列分析数据文件
df <- dcast(data[,c("CODE","date","covidsy")],CODE~date)
rownames(df) <- df[,1]
df <- df[,-1]

# 构建对象，填补缺失值，标准化等
dm <- data.matrix(df)                   # 数据框转换为矩阵
ESet <- new("ExpressionSet",exprs = dm) # 构建对象
ESet <- filter.NA(ESet, thres=0.25)     # 过滤缺失值超过“25%”的基因
ESet <- fill.NA(ESet,mode="knn")        # knn算法填补缺失值
ESet <- filter.std(ESet,min.std=0)      # 根据标准差去除样本间差异太小的基因
gene.s <- standardise(ESet)             # 标准化
exprs(gene.s)                           # 查看处理后的数据

# 聚类
c <- 5                 # 设置聚类个数
m <- mestimate(gene.s) # 评估出最佳的m值
set.seed(123456789)         # 设置随机种子，防止每次聚类的结果都不一样，无法复现
cl <- mfuzz(gene.s, c = c, m = m)
cl                     # 查看每个基因聚到哪个类当中
cl$size                # 查看每个cluster中的基因个数
cl$membership          # 查看基因和cluster之间的membership。如果两个基因对于一个特定的cluster都有高的membership score，那么他们通常来说表达模式是相似的

# 绘图
mfuzz.plot(
  gene.s,
  cl,
  mfrow=c(2,3),# 图形排列方式，2行3列
  new.window= FALSE) # 是否在新窗口打开

gene_cluster <- as.data.frame(cbind(cl$cluster, cl$membership))
gene_cluster$CODE <- rownames(gene_cluster)
colnames(gene_cluster)[1] <- "cluster"

city_covidsy <- data %>%
  group_by(CODE) %>%
  summarise(covidsy = mean(covidsy,na.rm = TRUE))
city_covidsy$CODE <- as.character(city_covidsy$CODE)
city_covidsy <- full_join(city_covidsy,gene_cluster,by = c("CODE"="CODE"))
cluster_city_covidsy <- city_covidsy %>%
  group_by(cluster) %>%
  summarise(covidsy = mean(covidsy,na.rm = TRUE))
gene_cluster$cluster_1[gene_cluster$cluster==5] <- 1
gene_cluster$cluster_1[gene_cluster$cluster==1] <- 2
gene_cluster$cluster_1[gene_cluster$cluster==4] <- 3
gene_cluster$cluster_1[gene_cluster$cluster==2] <- 4
gene_cluster$cluster_1[gene_cluster$cluster==3] <- 5

gene_cluster_1 <- full_join(map, gene_cluster, by = c("市代码" = "CODE"))

# 绘制图表
pdf("D:/covid/data/figs/update/Fig spatiotemporal pattern of covidsy.pdf", width=5, height=6)
ggplot(gene_cluster_1) + 
  geom_sf(aes(fill = as.factor(cluster_1)), lwd = 0) +
  scale_fill_manual(values = colors, na.value = "#f3f2f2") +
  labs(fill = "spatiotemporal pattern of search query indexes (keyword: COVID-19 Symptoms)") + 
  theme_void() +
  guides(fill = guide_legend(title = "Legend Title"))
dev.off()


data_mean <- data %>%
  group_by(CODE) %>%
  summarise(cases = mean(cases,na.rm = TRUE),
            covid = mean(covid,na.rm = TRUE),
            covidsy = mean(covidsy ,na.rm = TRUE))
data_mean$CODE <- as.character(data_mean$CODE)
data_mean1 <- full_join(map, data_mean, by = c("市代码" = "CODE"))

data_mean1_cases <- data_mean1[!is.na(data_mean1$cases),] 
nb <- poly2nb(as_Spatial(data_mean1_cases$geometry))
lw <- nb2listw(nb,zero.policy = TRUE)

# 计算莫兰指数
moran <- moran.test(data_mean1_cases$cases, listw = lw,zero.policy = TRUE)
moran

data_mean1_covid <- data_mean1[!is.na(data_mean1$covid),] 
nb <- poly2nb(as_Spatial(data_mean1_covid$geometry))
lw <- nb2listw(nb,zero.policy = TRUE)

# 计算莫兰指数
moran <- moran.test(data_mean1_covid$covid, listw = lw,zero.policy = TRUE)
moran

data_mean1_covidsy <- data_mean1[!is.na(data_mean1$covidsy),] 
nb <- poly2nb(as_Spatial(data_mean1_covidsy$geometry))
lw <- nb2listw(nb,zero.policy = TRUE)

# 计算莫兰指数
moran <- moran.test(data_mean1_covidsy$covidsy, listw = lw,zero.policy = TRUE)
moran



########################################################################################
phase_data <- data[,c("CODE","date","cases","covid","sei")]
# Use unadjusted case counts to identify epidemic states.
phase_data$cases <- cases_original
# Identify noise and signal within runs of at least 3 consecutive calendar days.
phase_data$date <- as.Date(phase_data$date)
noise_index <- rep(FALSE, nrow(phase_data))
signal_index <- rep(FALSE, nrow(phase_data))
min_consecutive_count <- 3
for (i in unique(phase_data$CODE[!is.na(phase_data$CODE)])) {
  index <- which(phase_data$CODE == i)
  index <- index[order(phase_data$date[index])]
  data_n <- phase_data[index, ]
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
noise_data <- phase_data
signal_data <- phase_data

# Zero masking for clustering; retain genuinely missing observations as NA.
valid_case <- !is.na(phase_data$CODE) & !is.na(phase_data$date) &
  is.finite(phase_data$cases) & phase_data$cases >= 0
noise_data$covid[!valid_case] <- NA
signal_data$covid[!valid_case] <- NA
noise_data$covid[valid_case & !noise_index & !is.na(noise_data$covid)] <- 0
signal_data$covid[valid_case & !signal_index & !is.na(signal_data$covid)] <- 0
noise_data <- noise_data[order(noise_data$sei,noise_data$date,decreasing = F),]
signal_data <- signal_data[order(signal_data$sei,signal_data$date,decreasing = F),]
summary(noise_data)
summary(signal_data)


# 读取时间序列分析数据文件
df <- dcast(noise_data[,c("CODE","date","covid")],CODE~date)
rownames(df) <- df[,1]
df <- df[,-1]

# 构建对象，填补缺失值，标准化等
dm <- data.matrix(df)                   # 数据框转换为矩阵
ESet <- new("ExpressionSet",exprs = dm) # 构建对象
ESet <- filter.NA(ESet, thres=0.25)     # 过滤缺失值超过“25%”的基因
ESet <- fill.NA(ESet,mode="knn")        # knn算法填补缺失值
ESet <- filter.std(ESet,min.std=0)      # 根据标准差去除样本间差异太小的基因
gene.s <- standardise(ESet)             # 标准化
exprs(gene.s)                           # 查看处理后的数据

# 聚类
c <- 5                 # 设置聚类个数
m <- mestimate(gene.s) # 评估出最佳的m值
set.seed(123456789)         # 设置随机种子，防止每次聚类的结果都不一样，无法复现
cl <- mfuzz(gene.s, c = c, m = m)
cl                     # 查看每个基因聚到哪个类当中
cl$size                # 查看每个cluster中的基因个数
cl$membership          # 查看基因和cluster之间的membership。如果两个基因对于一个特定的cluster都有高的membership score，那么他们通常来说表达模式是相似的

# 绘图
mfuzz.plot(
  gene.s,
  cl,
  mfrow=c(5,1),# 图形排列方式，2行3列
  new.window= FALSE) # 是否在新窗口打开

gene_cluster <- as.data.frame(cbind(cl$cluster, cl$membership))
gene_cluster$CODE <- rownames(gene_cluster)
colnames(gene_cluster)[1] <- "cluster"

sei_values$CODE <- as.character(sei_values$CODE)
gene_cluster <- full_join(gene_cluster, sei_values, by = c("CODE" = "CODE"))
gene_cluster <- gene_cluster[!is.na(gene_cluster$cluster),]
summary(gene_cluster$sei)
gene_cluster$sei <- (gene_cluster$sei - min(gene_cluster$sei)) / (max(gene_cluster$sei) - min(gene_cluster$sei))
mean_cluster <- gene_cluster %>%
  group_by(cluster) %>%
  summarise(sei = mean(sei,na.rm = TRUE))

library(pheatmap)
noise_data$CODE <- as.character(noise_data$CODE)
noise_data <- full_join(noise_data, gene_cluster[,c("CODE","cluster")], by = c("CODE" = "CODE"))
noise_data <- noise_data[!is.na(noise_data$cluster),]
noise_data <- noise_data[order(noise_data$cluster,noise_data$sei,decreasing = F),]
noise_data$covid <- log(noise_data$covid+0.1)
# Keep CODE as the unique city identifier and order rows by cluster and SEI.
noise_city_order <- unique(noise_data[,c("CODE","cluster","sei")])
noise_city_order <- noise_city_order[order(noise_city_order$cluster,noise_city_order$sei,decreasing = F),]
if (anyDuplicated(noise_city_order$CODE) || anyDuplicated(noise_data[,c("CODE","date")])) {
  stop("Duplicate city or city-date records in the noise heatmap.")
}

cluster_noise_data <- dcast(noise_data[,c("CODE","date","covid")], CODE~date, value.var = "covid")
rownames(cluster_noise_data) <- cluster_noise_data$CODE
cluster_noise_data <- cluster_noise_data[,-1,drop = FALSE]
cluster_noise_data <- cluster_noise_data[as.character(noise_city_order$CODE),,drop = FALSE]
cluster_noise_data <- exp(cluster_noise_data)*100
cluster_noise_data <- log(cluster_noise_data)

pheatmap(cluster_noise_data,  #要绘制热图的矩阵
         color = colorRampPalette(c("#fef9cd", "#f8ca00", "#e97f02", "#bd1550", "#490a3d"))(100), #热图色块颜色是从蓝到红分为100个等级
         #color = colorRampPalette(c("#e71d34","white","#0595c9"))(100), #热图色块颜色是从蓝到红分为100个等级
         #breaks = breaks,
         #display_numbers = dot_matrix,
         #border_color = color_matrix,  #热图中每个色块的边框颜色，NA表示无边框
         #scale = "row", #按行进行归一化，"column"表示按列，"none"表示不进行归一化
         cluster_rows = FALSE, #是否对行进行聚类
         cluster_cols = FALSE, #是否对列进行聚类
         legend = TRUE, #是否显示图例
         #legend_breaks = c(-2, -1, 0, 1, 2), #设置图例的断点
         #legend_labels = c("low","","heigh"), #设置图例断点处的标签
         show_rownames = FALSE, #是否显示行名
         show_colnames = FALSE, #是否显示列名
         na_col = "#fffff2",
         fontsize = 12 #字体大小，可以通过fontsize_row、fontsize_col参数分别设置行列名的字体大小
)






# 读取时间序列分析数据文件
df <- dcast(signal_data[,c("CODE","date","covid")],CODE~date)
rownames(df) <- df[,1]
df <- df[,-1]

# 构建对象，填补缺失值，标准化等
dm <- data.matrix(df)                   # 数据框转换为矩阵
ESet <- new("ExpressionSet",exprs = dm) # 构建对象
ESet <- filter.NA(ESet, thres=0.25)     # 过滤缺失值超过“25%”的基因
ESet <- fill.NA(ESet,mode="knn")        # knn算法填补缺失值
ESet <- filter.std(ESet,min.std=0)      # 根据标准差去除样本间差异太小的基因
gene.s <- standardise(ESet)             # 标准化
exprs(gene.s)                           # 查看处理后的数据

# 聚类
c <- 5                 # 设置聚类个数
m <- mestimate(gene.s) # 评估出最佳的m值
set.seed(123456789)         # 设置随机种子，防止每次聚类的结果都不一样，无法复现
cl <- mfuzz(gene.s, c = c, m = m)
cl                     # 查看每个基因聚到哪个类当中
cl$size                # 查看每个cluster中的基因个数
cl$membership          # 查看基因和cluster之间的membership。如果两个基因对于一个特定的cluster都有高的membership score，那么他们通常来说表达模式是相似的

# 绘图
mfuzz.plot(
  gene.s,
  cl,
  mfrow=c(5,1),# 图形排列方式，2行3列
  new.window= FALSE) # 是否在新窗口打开

gene_cluster <- as.data.frame(cbind(cl$cluster, cl$membership))
gene_cluster$CODE <- rownames(gene_cluster)
colnames(gene_cluster)[1] <- "cluster"

sei_values$CODE <- as.character(sei_values$CODE)
gene_cluster <- full_join(gene_cluster, sei_values, by = c("CODE" = "CODE"))
gene_cluster <- gene_cluster[!is.na(gene_cluster$cluster),]
summary(gene_cluster$sei)
gene_cluster$sei <- (gene_cluster$sei - min(gene_cluster$sei)) / (max(gene_cluster$sei) - min(gene_cluster$sei))
mean_cluster <- gene_cluster %>%
  group_by(cluster) %>%
  summarise(sei = mean(sei,na.rm = TRUE))

library(pheatmap)
signal_data$CODE <- as.character(signal_data$CODE)
signal_data <- full_join(signal_data, gene_cluster[,c("CODE","cluster")], by = c("CODE" = "CODE"))
signal_data <- signal_data[!is.na(signal_data$cluster),]
signal_data <- signal_data[order(signal_data$cluster,signal_data$sei,decreasing = F),]
signal_data$covid <- log(signal_data$covid+0.1)
# Keep CODE as the unique city identifier and order rows by cluster and SEI.
signal_city_order <- unique(signal_data[,c("CODE","cluster","sei")])
signal_city_order <- signal_city_order[order(signal_city_order$cluster,signal_city_order$sei,decreasing = F),]
if (anyDuplicated(signal_city_order$CODE) || anyDuplicated(signal_data[,c("CODE","date")])) {
  stop("Duplicate city or city-date records in the signal heatmap.")
}

cluster_signal_data <- dcast(signal_data[,c("CODE","date","covid")], CODE~date, value.var = "covid")
rownames(cluster_signal_data) <- cluster_signal_data$CODE
cluster_signal_data <- cluster_signal_data[,-1,drop = FALSE]
cluster_signal_data <- cluster_signal_data[as.character(signal_city_order$CODE),,drop = FALSE]
cluster_signal_data <- exp(cluster_signal_data)*100
cluster_signal_data <- log(cluster_signal_data)

pheatmap(cluster_signal_data,  #要绘制热图的矩阵
         color = colorRampPalette(c("#fef9cd", "#f8ca00", "#e97f02", "#bd1550", "#490a3d"))(100), #热图色块颜色是从蓝到红分为100个等级
         #color = colorRampPalette(c("#e71d34","white","#0595c9"))(100), #热图色块颜色是从蓝到红分为100个等级
         #breaks = breaks,
         #display_numbers = dot_matrix,
         #border_color = color_matrix,  #热图中每个色块的边框颜色，NA表示无边框
         #scale = "row", #按行进行归一化，"column"表示按列，"none"表示不进行归一化
         cluster_rows = FALSE, #是否对行进行聚类
         cluster_cols = FALSE, #是否对列进行聚类
         legend = TRUE, #是否显示图例
         #legend_breaks = c(-2, -1, 0, 1, 2), #设置图例的断点
         #legend_labels = c("low","","heigh"), #设置图例断点处的标签
         show_rownames = FALSE, #是否显示行名
         show_colnames = FALSE, #是否显示列名
         na_col = "#fffff2",
         fontsize = 12 #字体大小，可以通过fontsize_row、fontsize_col参数分别设置行列名的字体大小
)







signal_mean <- signal_data %>%
  group_by(CODE) %>%
  summarise(covid = mean(covid,na.rm = TRUE))
signal_mean$CODE <- as.character(signal_mean$CODE)
signal_mean1 <- full_join(map, signal_mean, by = c("市代码" = "CODE"))

data_mean1_covid_signal <- signal_mean1[!is.na(signal_mean1$covid),] 
nb <- poly2nb(as_Spatial(data_mean1_covid_signal$geometry))
lw <- nb2listw(nb,zero.policy = TRUE)

# 计算莫兰指数
moran <- moran.test(data_mean1_covid_signal$covid, listw = lw,zero.policy = TRUE)
moran
