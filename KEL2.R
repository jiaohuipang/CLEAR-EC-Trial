####时间依赖ROC分析代码优化#####

# 1. 加载必要的包
library(readxl)
library(timeROC)
library(survival)
library(ggplot2)
library(patchwork) # 用于拼图
library(gridGraphics) # 用于处理基础绘图对象

# 2. 读取数据
desktop_path <- file.path(Sys.getenv("USERPROFILE"), "Desktop")
file_path <- file.path(desktop_path, "TimeROC.xlsx")
data <- read_excel(file_path)

# 3. 参数设置
eval_times <- c(6, 12, 18)
markers <- c("maxVAF", "ctDNA_conc")
outcomes <- list(
  PFS = list(time = "PFS_months", status = "PFS_status"),
  OS  = list(time = "OS_months",  status = "OS_status")
)

# 用于存储所有 AUC 结果的大表
all_plot_data <- data.frame()

# 开始循环分析 (PFS 和 OS)
for (out_name in names(outcomes)) {
  t_col <- outcomes[[out_name]]$time
  s_col <- outcomes[[out_name]]$status
  
  # 执行分析
  res_vaf <- timeROC(T=as.numeric(data[[t_col]]), delta=as.numeric(data[[s_col]]), 
                     marker=as.numeric(data$maxVAF), cause=1, times=eval_times, iid=TRUE)
  res_conc <- timeROC(T=as.numeric(data[[t_col]]), delta=as.numeric(data[[s_col]]), 
                      marker=as.numeric(data$ctDNA_conc), cause=1, times=eval_times, iid=TRUE)
  
  # 提取 95% CI
  ci_vaf <- confint(res_vaf)$CI_AUC / 100
  ci_conc <- confint(res_conc)$CI_AUC / 100
  
  # 整合绘图数据
  tmp_df <- data.frame(
    Time = rep(eval_times, 2),
    AUC = c(res_vaf$AUC, res_conc$AUC),
    Lower = c(ci_vaf[,1], ci_conc[,1]),
    Upper = c(ci_vaf[,2], ci_conc[,2]),
    Marker = rep(c("maxVAF", "ctDNA_concentration"), each = length(eval_times)),
    Outcome = out_name
  )
  all_plot_data <- rbind(all_plot_data, tmp_df)
  
  # 动态保存 timeROC 对象用于后续画 ROC 曲线
  assign(paste0("res_vaf_", out_name), res_vaf)
  assign(paste0("res_conc_", out_name), res_conc)
}

# 4. 定义绘图函数
# (A) 绘制 AUC 趋势散点图 (Y轴 0-1.2)
plot_auc_trend <- function(out_name) {
  df_sub <- all_plot_data[all_plot_data$Outcome == out_name, ]
  ggplot(df_sub, aes(x = factor(Time), y = AUC, color = Marker, group = Marker)) +
    geom_line(size = 0.8) + geom_point(size = 3) +
    geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.1) +
    scale_color_manual(values = c("maxVAF" = "#0072B2", "ctDNA_concentration" = "#E69F00")) +
    coord_cartesian(ylim = c(0, 1.1)) + # 设置 Y 轴 0-1.2
    labs(title = paste(out_name, "AUC Trends (95% CI)"), x = "Months", y = "AUC") +
    theme_bw() + theme(legend.position = "none")
}

# (B) 绘制 12个月 ROC 曲线
draw_roc_12m <- function(out_name) {
  rv <- get(paste0("res_vaf_", out_name))
  rc <- get(paste0("res_conc_", out_name))
  plot(rv, time = 12, col = "#0072B2", lwd = 2, title = FALSE)
  plot(rc, time = 12, col = "#E69F00", lwd = 2, add = TRUE)
  abline(0, 1, lty = 2, col = "grey")
  legend("bottomright", bty = "n", cex = 0.7,
         legend = c(paste0("VAF (AUC=", round(rv$AUC[2],2), ")"), 
                    paste0("Conc (AUC=", round(rc$AUC[2],2), ")")),
         col = c("#0072B2", "#E69F00"), lwd = 2)
  title(main = paste(out_name, "ROC (12 Months)"), cex.main = 1)
}

# 5. 导出 PDF
pdf(file.path(desktop_path, "ctDNA_PFS_OS_Combined_Analysis.pdf"), width = 10, height = 12)

# 设置布局：2行2列
# 第一行：PFS ROC 和 OS ROC
par(mfrow = c(2, 2))
draw_roc_12m("PFS")
draw_roc_12m("OS")

# 第二行：PFS 趋势图 和 OS 趋势图 (使用 ggplot)
# 注意：在 par 模式下组合 ggplot 需要特殊处理或直接排列
p_pfs <- plot_auc_trend("PFS") + theme(legend.position = "bottom")
p_os  <- plot_auc_trend("OS") + theme(legend.position = "bottom")

# 利用 patchwork 在当前页面的下半部分组合
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 2)))
print(p_pfs, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
print(p_os,  vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 2))

dev.off()

# 输出文字总结
print(all_plot_data)


###Bootstrap验证maxVAF
# 1. 加载包
library(readxl)
library(survival)
library(boot)

# 2. 读取并准备数据
desktop_path <- file.path(Sys.getenv("USERPROFILE"), "Desktop")
file_path <- file.path(desktop_path, "TimeROC.xlsx")
data <- read_excel(file_path)

# 构建包含时间、状态和标志物的 Dataframe
df <- data.frame(
  time   = as.numeric(data$PFS_months),   # 必须包含 PFS 时间
  status = as.numeric(data$PFS_status),   # 必须包含 PFS 状态
  vaf    = as.numeric(data$maxVAF),
  conc   = as.numeric(data$ctDNA_conc)
)
df <- na.omit(df) # 删除含有空值的行

# 3. 定义 Bootstrap 函数 (计算 HR)
boot_hr_func <- function(data, indices, cutoff, marker_name) {
  d <- data[indices, ] # 抽样后的数据
  
  # 按给定的 Cutoff 分为 High vs Low
  d$Group <- ifelse(d[[marker_name]] >= cutoff, 1, 0)
  
  # 如果抽样导致某一组全是0或全是1，Cox模型会失效，需处理
  if(length(unique(d$Group)) < 2) return(NA)
  
  # 运行 Cox 比例风险模型
  fit <- coxph(Surv(time, status) ~ Group, data = d)
  return(exp(coef(fit))) # 返回 Hazard Ratio (HR)
}

# 4. 执行验证 (以 MaxVAF 为例)
set.seed(123)
boot_results <- boot(data = df, 
                     statistic = boot_hr_func, 
                     R = 1000, 
                     cutoff = 0.0054, 
                     marker_name = "vaf")

# 5. 输出结果
print(boot_results)
# 提取 95% 置信区间
boot_ci <- boot.ci(boot_results, type = "perc")
print(boot_ci)


# 1. 提取 Bootstrap 结果中的所有 HR 值
# boot_results$t 存储了 1000 次迭代的 HR
boot_hrs <- boot_results$t
boot_hrs <- boot_hrs[!is.na(boot_hrs)] # 剔除无效值

# 2. 转换为 Log(HR) 以处理极值并使其符合正态分布
log_hrs <- log(boot_hrs)
orig_log_hr <- log(boot_results$t0)

# 3. 绘图
library(ggplot2)

p_boot <- ggplot(data.frame(x = log_hrs), aes(x = x)) +
  geom_histogram(aes(y = ..density..), bins = 50, fill = "#0072B2", alpha = 0.6, color = "white") +
  geom_density(color = "#0072B2", size = 1) +
  # 添加原始数据的 Log HR 线
  geom_vline(xintercept = orig_log_hr, linetype = "dashed", color = "red", size = 1) +
  # 添加 95% CI 下限线 (Log 尺度)
  geom_vline(xintercept = log(1.849), linetype = "dotted", color = "black", size = 1) +
  xlim(0, 10) +
  labs(title = "Bootstrap Validation of MaxVAF Cutoff (n=1000)",
       subtitle = "Red dashed line: Original Log(HR); Black dotted line: 95% CI Lower Bound",
       x = "Log(Hazard Ratio)",
       y = "Density") +
  theme_bw()

print(p_boot)

#####Bootstrap验证ctDNA concentration

# 1. 执行 ctDNA_conc 的 Bootstrap 验证 (R=1000)
set.seed(456) # 使用不同的随机种子
boot_results_conc <- boot(data = df, 
                          statistic = boot_hr_func, 
                          R = 1000, 
                          cutoff = 80.2626263, 
                          marker_name = "conc")

# 2. 输出统计结果
print("--- ctDNA Concentration Bootstrap Results ---")
print(boot_results_conc)

# 3. 计算 95% 置信区间 (百分位数法)
boot_ci_conc <- boot.ci(boot_results_conc, type = "perc")
print(boot_ci_conc)

# 提取 HR 数据
hrs_conc <- boot_results_conc$t
hrs_conc <- hrs_conc[!is.na(hrs_conc) & hrs_conc > 0] # 剔除无效值

# 准备绘图数据 (对 HR 取对数)
log_hrs_conc <- log(hrs_conc)
orig_log_hr_conc <- log(boot_results_conc$t0)
# 提取 CI 下限 (从之前的 print 结果中获取，假设为 1.42)
lower_ci_log <- log(boot_ci_conc$percent[4]) 
# 使用 ggplot2 绘图
p_conc <- ggplot(data.frame(x = log_hrs_conc), aes(x = x)) +
  geom_histogram(aes(y = ..density..), bins = 40, fill = "#0072B2", alpha = 0.6, color = "white") +
  geom_density(color = "#0072B2", size = 1) +
  geom_vline(xintercept = orig_log_hr_conc, linetype = "dashed", color = "red", size = 1) +
  geom_vline(xintercept = lower_ci_log, linetype = "dotted", color = "black", size = 1) +
  xlim(0, 10) +
  annotate("text", x = orig_log_hr_conc, y = 0.1, label = "Original HR", color = "red", angle = 90, vjust = -0.5) +
  labs(title = "Bootstrap Validation: ctDNA Concentration",
       subtitle = paste0("Cutoff: 80.26 | 95% CI Lower Bound (HR): ", round(exp(lower_ci_log), 2)),
       x = "Log(Hazard Ratio)",
       y = "Density") +
  theme_bw()

print(p_conc)

# 加载合并图表包
if(!require(patchwork)) install.packages("patchwork")
library(patchwork)

# 统一两张图的风格，以便合并
p_boot_fixed <- p_boot + labs(title = "A: MaxVAF Bootstrap Validation (Cutoff 0.0054)")
p_conc_fixed <- p_conc + labs(title = "B: ctDNA Conc Bootstrap Validation (Cutoff 80.26)")

# 合并并保存
# 宽度设置为 6，高度设置为 10 左右（比例更协调）
combined_plot <- p_boot_fixed / p_conc_fixed

desktop_path <- file.path(Sys.getenv("USERPROFILE"), "Desktop")
ggsave(file.path(desktop_path, "Figure_Bootstrap_Validation.pdf"), 
       plot = combined_plot, width = 6, height = 10)

print("PDF 已成功导出至桌面")

###ctDNA BH矫正####
# 1. 准备数据
# PFS 家族
pfs_p <- c(0.246, 0.376, 0.00107, 0.00127, 0.0477, 0.0381)
pfs_labels <- c("Baseline_ctDNA", "C3D1_ctDNA", "C3D1_maxVAF", "C3D1_conc", "CPR_maxVAF", "CPR_conc")

# OS 家族
os_p <- c(0.142, 0.298, 0.0273, 0.0168, 0.673, 0.376)
os_labels <- c("Baseline_ctDNA", "C3D1_ctDNA", "C3D1_maxVAF", "C3D1_conc", "CPR_maxVAF", "CPR_conc")

# 2. 分别进行 BH 校正
pfs_q <- p.adjust(pfs_p, method = "BH")
os_q  <- p.adjust(os_p, method = "BH")

# 3. 合并结果表
results_split <- data.frame(
  Biomarker = pfs_labels,
  PFS_Nominal_P = pfs_p,
  PFS_FDR_q = round(pfs_q, 4),
  OS_Nominal_P = os_p,
  OS_FDR_q = round(os_q, 4)
)

# 添加显著性判定
results_split$PFS_Sig <- ifelse(results_split$PFS_FDR_q < 0.05, "*", "")
results_split$OS_Sig  <- ifelse(results_split$OS_FDR_q < 0.05, "*", "")

print(results_split)

############ R packages ############
library(stringr)
library(openxlsx)
library("survival")
library("survminer")
require("survminer")

file_path <- 'C:\\Users\\Admin\\Desktop'
survival_file <- "pMMR ctDNAcox.xlsx"
setwd(file_path)
mydat <- read.xlsx(survival_file,colNames = T, sheet = 1)


covariates <- colnames(mydat)[6:ncol(mydat)]

mult_formula_f <- sapply(covariates,function(x)as.formula(paste('Surv(PFS, PFS_status) ~ ', x)))
mult_model_f <- lapply(mult_formula_f, function(x){coxph(x, data=mydat)})
mult_result_f <- lapply(mult_model_f,
                        function(x){ 
                          x <- summary(x)
                          co <- signif(x$coefficients[, "coef"][1], digits = 5)
                          hr <- signif(x$coefficients[, "exp(coef)"][1], digits = 3)
                          p.waldz <- signif(x$coefficients[, "Pr(>|z|)"], digits = 3)
                          p.logrank <- signif(x$sctest["pvalue"], digits = 3)
                          HR.confint.lower <- signif(x$conf.int[,"lower .95"][1], digits =3)
                          HR.confint.upper <- signif(x$conf.int[,"upper .95"][1], digits =3)
                          HR <- paste0(hr,"(",HR.confint.lower, "~", HR.confint.upper, ")")
                          res<-c(co, HR, p.waldz, p.logrank)
                          names(res)<-c("Beta", "HR(95% CI for HR)", "Z_pval","Logrank_pval")
                          return(res)
                        })
results_f <- t(as.data.frame(mult_result_f, check.names = FALSE))
coxout_f <- as.data.frame(results_f)
write.table(coxout_f, file="C:\\Users\\Admin\\Desktop\\PFSCOX.all.tsv", row.names = T, col.names = T, sep = '\t', quote = F)
mark <- coxout_f[which(as.numeric(as.character(coxout_f$Logrank_pval))<=0.1), ]
write.table(mark, file="C:\\Users\\Admin\\Desktop\\PFSCOX.marked.tsv", row.names = T, col.names = T, sep = '\t', quote = F)

####TMB 时间依赖ROC分析代码#####

# 1. 加载必要的包
library(readxl)
library(timeROC)
library(survival)
library(ggplot2)
library(grid)

# 2. 读取数据
desktop_path <- file.path(Sys.getenv("USERPROFILE"), "Desktop")
file_path <- file.path(desktop_path, "TMBROC.xlsx")
data <- read_excel(file_path)

# 3. 参数设置
eval_times <- c(6, 12, 18)
outcomes <- list(
  PFS = list(time = "PFS_months", status = "PFS_status"),
  OS  = list(time = "OS_months",  status = "OS_status")
)

# 用于存储 TMB 的 AUC 结果
tmb_plot_data <- data.frame()

# 开始循环分析 (PFS 和 OS)
for (out_name in names(outcomes)) {
  t_col <- outcomes[[out_name]]$time
  s_col <- outcomes[[out_name]]$status
  
  # 执行 TMB 的 timeROC 分析
  # 确保 TMB、时间、状态列均为数值型
  res_tmb <- timeROC(T = as.numeric(data[[t_col]]), 
                     delta = as.numeric(data[[s_col]]), 
                     marker = as.numeric(data$TMB), 
                     cause = 1, 
                     times = eval_times, 
                     iid = TRUE)
  
  # 提取 95% CI (timeROC 的 CI 默认为百分数，需除以 100)
  ci_tmb <- confint(res_tmb)$CI_AUC / 100
  
  # 整合绘图数据
  tmp_df <- data.frame(
    Time = eval_times,
    AUC = res_tmb$AUC,
    Lower = ci_tmb[,1],
    Upper = ci_tmb[,2],
    Marker = "TMB",
    Outcome = out_name
  )
  tmb_plot_data <- rbind(tmb_plot_data, tmp_df)
  
  # 动态保存对象以便后续绘图
  assign(paste0("res_tmb_", out_name), res_tmb)
}

# 4. 定义绘图函数
# (A) 绘制 TMB 的 AUC 趋势图
plot_tmb_trend <- function(out_name) {
  df_sub <- tmb_plot_data[tmb_plot_data$Outcome == out_name, ]
  ggplot(df_sub, aes(x = factor(Time), y = AUC, group = 1)) +
    geom_line(size = 1, color = "#D55E00") + 
    geom_point(size = 4, color = "#D55E00") +
    geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.1, color = "#D55E00") +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "grey50") +
    coord_cartesian(ylim = c(0, 1.1)) +
    labs(title = paste(out_name, "TMB AUC Trends"), x = "Months", y = "AUC") +
    theme_bw()
}

# (B) 绘制 TMB 12个月的 ROC 曲线
draw_tmb_roc_12m <- function(out_name) {
  rt <- get(paste0("res_tmb_", out_name))
  # 索引 2 通常对应 eval_times 中的 12 个月
  auc_12m <- round(rt$AUC[2], 3)
  
  plot(rt, time = 12, col = "#D55E00", lwd = 3, title = FALSE)
  abline(0, 1, lty = 2, col = "grey")
  legend("bottomright", bty = "n", 
         legend = paste0("TMB (AUC=", auc_12m, ")"), 
         col = "#D55E00", lwd = 3)
  title(main = paste(out_name, "TMB ROC (12 Months)"), cex.main = 1.2)
}

# 5. 导出 PDF
pdf(file.path(desktop_path, "TMB_Only_TimeROC_Analysis.pdf"), width = 10, height = 10)

# 设置 2x2 布局
par(mfrow = c(2, 2))

# 第一行：12个月 ROC (PFS & OS)
draw_tmb_roc_12m("PFS")
draw_tmb_roc_12m("OS")

# 第二行：AUC 趋势图 (PFS & OS)
# 使用 grid 布局将 ggplot 放入基础绘图面板
pushViewport(viewport(layout = grid.layout(2, 2)))
print(plot_tmb_trend("PFS"), vp = viewport(layout.pos.row = 2, layout.pos.col = 1))
print(plot_tmb_trend("OS"),  vp = viewport(layout.pos.row = 2, layout.pos.col = 2))

dev.off()

# 屏幕输出结果
print(tmb_plot_data)

####onco热图#####
############input file parameter#####################################
##############set dirctory#################
file_path <- 'C:\\Users\\Admin\\Desktop'
##############input name file##############
patient_file <- 'onco.xlsx'
########genelist file name################
####whether have genelist file###
own_gene <- 0
gene_list_file <- 'onco_gene_group.xlsx'

###################special parameter setting#########################
###########whether is common plot##########
common<-0
#############select group color############
color_order<-2
#########gene numbers###############
all_gene <- 0
num_gene <- 40
########whether is clustered##############
auto_cluster <- 0
#########whether show bottom name#########
show_name <- 1
######1:genelist order; 0:genelist frequency order
row_order <- 1

#################picture style######################################
####size of output figure#########
my_height <- 10
my_width <- 14
######no modify parameter#########
my_font <- 14
top_bar <- 50
right_bar <- 28
right_legend <- 6
bottom_bar <- 6

############library R packages#############
library(RColorBrewer)
library(stringr)
library(ComplexHeatmap)
library(openxlsx)

#########input file################
setwd(file_path)
df<-unique(read.xlsx(patient_file,colNames = T, sheet = 1))
if(dim(df)[2]==3){
  colnames(df)<-c("X1","X2","X3")
  df$X1<-str_trim(df$X1)
  df$X2<-str_trim(toupper(df$X2))
  df$X3 <- str_trim(toupper(df$X3))
  fourth_column<-0
}else if(dim(df)[2]==4){
  fourth_column<-1
  colnames(df)<-c("X1","X2","X3","X4")
  df$X1<-str_trim(df$X1)
  df$X2<-str_trim(toupper(df$X2))
  df$X3 <- str_trim(toupper(df$X3))
  df$X4<-str_trim(df$X4)
}

df <- as.data.frame(apply(df, 2, gsub, pattern = ' ', replacement = '_'))
if(common==1){
  df$X3 <- str_trim(toupper(df$X3))
  mutant<-sort(unique(df$X3))
  my_mu<-mutant
}else if(common==0){
  ########mutant type############################
  my_mu <- toupper(c('FRAMESHIFT','MISSENSE','INFRAME_INDEL','SPLICING','stop_gained','Fusion',"CN_AMP",'CN_DEL','others','below60','above60','EEC','SEC','HGSC','CS','US','No','ResponseNA','PD','PR','SD','Pathway','Yes'))
}

####caculate gene frequency###########
alldata<-df[,1:3]
data<-unique(alldata[,1:2])
samplenum<-length(unique(alldata[,1]))
genenumber<-sort(table(factor(data[,2])),decreasing=TRUE)
GeneNum<-data.frame(as.matrix(row.names(genenumber)),genenumber)
frequenc<-as.matrix(genenumber/samplenum)
frequencs<-data.frame(as.matrix(row.names(frequenc)),frequenc[,1])

if(own_gene == 1){
  gene_chr <- as.matrix(read.xlsx(gene_list_file,colNames = F, sheet = 1))
}else{
  gene_chr <- names(sort(table(df$X2), decreasing = T))
}

if(own_gene==0){
  gene_chr<-unlist(frequencs[,1])
}else if(own_gene==1){
  gene_chr<-unlist(str_trim(toupper(gene_chr)))
}


###########set mutant colors######################
my_col <- c(brewer.pal(8, 'Set1'), 'navajowhite3', 'midnightblue', 'khaki1', 'seagreen4', 'turquoise2', 'deeppink')
# my_col <- c('midnightblue', 'firebrick1', 'yellowgreen', 'lightslateblue', 'darkorange', 'deepskyblue', 'chocolate4', 'wheat3',
#             'deeppink', 'lightpink', 'khaki1', 'seagreen4', 'turquoise2',
#             'midnightblue', 'firebrick1', 'darkorange', 'yellowgreen', 'lightslateblue')


#########group colors#########################
if(common==0 & fourth_column==1){
  
  if(length(unique(df$X4))==1){
    if(fourth_column==1){
      col_group<-c('cadetblue1', 'brown1', 'deepskyblue', 'darkgoldenrod1', 'yellow', 'springgreen', 'royalblue1', 'slateblue1')
      col_group<-col_group[color_order]
    }
  }else{
    col_group <- c('cadetblue1', 'brown1', 'deepskyblue', 'darkgoldenrod1', 'yellow', 'springgreen', 'royalblue1', 'slateblue1')
  }
  
}else{
  col_group <- c('cadetblue1', 'brown1', 'deepskyblue', 'darkgoldenrod1', 'yellow', 'springgreen', 'royalblue1', 'slateblue1')
}


get_index <- function(each_mutation_chr, my_col, my_mu){
  print(each_mutation_chr)
  index <- which(each_mutation_chr == my_mu)
  print(index)
  return(my_col[index])
}

update_list <- function(x) {
  if(x[['X2']] %in% gene_chr & x[['X2']] != ''){
    final_list[[x[['X3']]]][x[['X2']], x[['X1']]] <<- 1
  }
}

if(show_name == 1){
  my_show_name = 'T'
}else{
  my_show_name = 'F'
}


if(fourth_column == 1){
  df <- df[order(df$X4), ]
  my_levels <- unique(df$X1)
  df$X1 <- factor(df$X1, levels = my_levels)
}
if(common==1){
  mutation_chr <- names(sort(table(df$X3), decreasing = T))
  mutation_chr <- sort(mutation_chr[mutation_chr != ''])
}else if(common==0){
  aa<-intersect(sort(my_mu),sort(unique(df$X3)))
  bb<-as.character(sort(unique(df$X3)))
  if(identical(aa,bb)){
    mutation_chr <-my_mu
    mutation_chr <- mutation_chr[mutation_chr != '']
  }else{
    mutation_chr <- names(sort(table(df$X3), decreasing = T))
    mutation_chr <- sort(mutation_chr[mutation_chr != ''])
  }
}

mutation_len <- length(mutation_chr)

gene_chr <- gene_chr[gene_chr != '']
gene_len <- length(gene_chr)

if(all_gene ==  0 & gene_len > num_gene){
  gene_len <- num_gene
  gene_chr <- gene_chr[1:num_gene]
}

patient_chr <- unique(df$X1)
patient_len <- length(patient_chr)
pre_matrix <- matrix(0, nrow = gene_len, ncol = patient_len,
                     dimnames = list(gene_chr, patient_chr))
final_list <- vector(mode = 'list', length = mutation_len)
names(final_list) <- mutation_chr
final_list <<- lapply(final_list, function(x) pre_matrix)
df$X1 <- as.character(df$X1)
if(mutation_len > 14){
  other_col <- sample(colours(), mutation_len - 14, replace = F)
  my_col <- c(my_col, other_col)
}

col <- sapply(mutation_chr, get_index, my_col, my_mu)

legend_order <- names(col)
ratio <- 1 / mutation_len
nnn <<- mutation_len
backgr_mutation <- c('background', mutation_chr)
generate_alter_fun <- function(x, col){
  if(x == 'background'){
    eval(parse(text = "function(x, y, w, h) {
               grid.rect(x, y, w-unit(0.5, 'mm'), h-unit(0.5, 'mm'),
               gp = gpar(fill = '#CCCCCC', col = 'NA'))}"))
  }else{
    fun_command <- paste0("function(x, y, w, h) {
                        grid.rect(x, y, w-unit(0.5, 'mm'), h*", nnn, "*", ratio, "-unit(0.5, 'mm'),
                        gp = gpar(fill = '", col[x], "', col = 'NA'))}")
    nnn <<- nnn - 1
    eval(parse(text = fun_command))
  }
}
junk <- apply(df, 1, update_list)
alter_fun_str <- lapply(backgr_mutation, generate_alter_fun, col)
names(alter_fun_str) <- backgr_mutation

filename<-strsplit(basename(patient_file),split="[.]")[[1]][1]

if(all_gene ==0){
  out_name <- paste0(paste0(filename,".top",num_gene), '.pdf')
}else if(all_gene ==1){
  out_name <- paste0(paste0(filename,".all"), '.pdf')
}

if(own_gene==0){
  colnames(frequencs)<-c("GeneName","Frequency")
  write.xlsx(frequencs,paste0(filename,".all.frequency.xlsx"))
}else if(own_gene==1){
  colnames(frequencs)<-c("GeneName","Frequency")
  gene_subset<-frequencs[match(gene_chr,frequencs[,1],0L),]
  frequency<-gene_subset[order(gene_subset[,2],decreasing = T),]
  write.xlsx(frequencs,paste0(filename,".all.frequency.xlsx"))
  write.xlsx(frequency,paste0(filename,".genelist.frequency.xlsx"))
  out_name<-paste0(paste0(filename,".genelist"), '.pdf')
}
pdf(file = out_name, height = my_height, width = my_width)

basic_function_string = "oncoPrint(final_list,
alter_fun = alter_fun_str,
col = col,
pct_gp = gpar(fontsize = my_font),
top_annotation_height = unit(top_bar,'mm'),
row_names_gp = gpar(fontsize = my_font),
row_barplot_width = unit(right_bar, 'mm'),
show_column_names = as.logical(my_show_name),
pct_digits = 1,
heatmap_legend_param = list(title = 'Alterations',
title_gp = gpar(fontsize = my_font),
labels_gp = gpar(fontsize = my_font),
labels = legend_order,
grid_height = unit(right_legend, 'mm'),
grid_width = unit(right_legend, 'mm')),
"

last_function_string = "axis_gp = gpar(fontsize = my_font))"

if(row_order == 1){
  to_be_add <- "row_order = NULL,"
  basic_function_string <- paste0(basic_function_string, to_be_add)
}

if(auto_cluster == 0){
  to_be_add <- "column_order = NULL,"
  basic_function_string <- paste0(basic_function_string, to_be_add)
}

if(fourth_column == 0){
  whole_function_string <- paste0(basic_function_string, last_function_string)
}else{
  two_col <- unique(df[c('X1', 'X4')])
  fourth <- two_col$X4
  fourth_group <- unique(fourth)
  fourth_group_len <- length(fourth_group)
  col_group_list <- list(type = NULL)
  col_group_list$type <- col_group[1:fourth_group_len]
  names(col_group_list$type) <- fourth_group
  
  fourth_string = "bottom_annotation = HeatmapAnnotation(df = data.frame(type = fourth), col = col_group_list,
  annotation_legend_param = list(title = 'Groups',
  title_gp = gpar(fontsize = my_font),
  labels_gp = gpar(fontsize = my_font),
  grid_height = unit(bottom_bar, 'mm'),
  grid_width = unit(bottom_bar, 'mm')),
  annotation_height = unit(bottom_bar,'mm')),"
  
  whole_function_string <- paste0(basic_function_string, fourth_string, last_function_string)
}

print(whole_function_string)
eval(parse(text = whole_function_string))
dev.off()


print(paste0("numbers of gene:",gene_len, "; numbers of samples: ",patient_len))
print(paste0("Height of figure:", my_height,"; width of figure: ", my_width))
print(out_name)

####multi cox#####
library(rms)
library(Hmisc)
file_path <- 'C:\\Users\\Admin\\Desktop'
survival_file <- "multicox.xlsx"
setwd(file_path)
t <- read.xlsx(survival_file,colNames = T, sheet = 1)

fit2<-coxph(Surv(PFS,PFS_status)~Age+Histology+Molecular_subtype+C3D1max,data=t)

summary(fit2)

x<-summary(fit2) 
result<- as.data.frame(coef(x)) 
HR <- round(x$coefficients[, "exp(coef)"], digits = 2) 
HR.CI.lower <- round(x$conf.int[,"lower .95"], digits =2) 
HR.CI.upper <- round(x$conf.int[,"upper .95"], digits =2) 
HR <- paste0(HR,"(",HR.CI.lower, "-", HR.CI.upper, ")") 
result$HR<-HR 
result$HR.CI.lower<-HR.CI.lower 
result$HR.CI.upper<-HR.CI.upper 
write.table(result, file="C:\\Users\\Admin\\Desktop\\PFS cox.csv", row.names = T, col.names = T, sep = ',', quote = F)

####ROC youden####
#### ROC Youden 分析并导出 PDF (横轴为 Specificity) ####
library(openxlsx)
library(pROC)
library(OptimalCutpoints) # 确保加载此包

# 1. 设置路径与读取数据
setwd("C:\\Users\\Admin\\Desktop")
datafile = "ROC AF.xlsx"
t <- read.xlsx(datafile, colNames = TRUE, sheet = 1)

# 2. 使用 pROC 计算 (用于绘图和 CI)
roc_obj <- roc(t$response ~ t$AF, 
               levels = c(0, 1), 
               direction = "<", 
               ci = TRUE, 
               conf.level = 0.95)

# 提取最佳截断点 (用于绘图标注)
best <- coords(roc_obj, "best", best.method = "youden", 
               ret = c("threshold", "sensitivity", "specificity"))

# 3. 使用 OptimalCutpoints 计算 (用于最后的 summary)
# 这一步修复了 "optimal.cutpoint.Youden" 找不到的问题
optimal.cutpoint.Youden <- optimal.cutpoints(
  X = "AF", 
  status = "response", 
  tag.healthy = 0,
  methods = "Youden", 
  data = t, 
  pop.prev = NULL,
  control = control.cutpoints(), 
  ci.fit = FALSE, 
  conf.level = 0.95, 
  trace = FALSE
)

# ---------------------------------------------------------
# 4. 导出 PDF (正方形比例，横轴为 Specificity)
# ---------------------------------------------------------

pdf("ROC_with_95CI_Specificity.pdf", width = 7, height = 7)

par(pty = "s", mar = c(5, 5, 4, 2) + 0.1)

plot(roc_obj, 
     legacy.axes = FALSE, 
     xlim = c(1, 0), 
     ylim = c(0, 1), 
     col = "#0072B2", 
     lwd = 3, 
     main = "ROC Curve (AUC with 95% CI)",
     xlab = "Specificity",
     ylab = "Sensitivity",
     print.auc = TRUE, 
     print.auc.x = 0.5, 
     print.auc.y = 0.3, 
     print.auc.pattern = "AUC = %.3f\n(95%% CI: %.3f-%.3f)",
     asp = 1)

grid(col = "gray90", lty = 1)
abline(1, -1, lty = 2, col = "gray50", lwd = 1.5)

points(best$specificity[1], best$sensitivity[1], 
       pch = 21, bg = "red", col = "black", cex = 2)

text(best$specificity[1], best$sensitivity[1],
     labels = sprintf(" Cutoff: %.3f\n Sens: %.2f\n Spec: %.2f",
                      best$threshold[1], best$sensitivity[1], best$specificity[1]),
     pos = 2, cex = 0.8, font = 2)

dev.off()

# ---------------------------------------------------------
# 5. 输出结果总结
# ---------------------------------------------------------
cat("PDF 导出成功！\n")
cat("AUC 95% CI 为: ", as.vector(roc_obj$ci), "\n")

# 现在这一句不会报错了
summary(optimal.cutpoint.Youden)