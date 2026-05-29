library(readxl)
library(dplyr)
library(xts)
library(waveslim)

read_stock_data_len1259 <- function(file_path) {
  # 1. 读取主数据
  dat <- read_excel(file_path, sheet = "Filtered_Data") %>%
    mutate(Date = as.Date(Date))
  
  # 2. 按文件中首次出现顺序提取股票和类别
  ticker_info <- dat %>%
    distinct(Ticker, Sector)
  
  # 3. 统计每只股票的长度
  ticker_len <- dat %>%
    group_by(Ticker) %>%
    summarise(n_obs = n(), .groups = "drop")
  
  # 4. 只保留长度等于 1259 的股票
  keep_ticker <- ticker_len %>%
    filter(n_obs == 1259) %>%
    pull(Ticker)
  
  # 5. 按原始出现顺序保留
  ticker_info_keep <- ticker_info %>%
    filter(Ticker %in% keep_ticker)
  
  stock_names <- as.character(ticker_info_keep$Ticker)
  true_class  <- as.character(ticker_info_keep$Sector)
  
  # 6. 构造 list，每个元素是一个二元时间序列
  mts_list <- lapply(stock_names, function(tk) {
    tmp <- dat %>%
      filter(Ticker == tk) %>%
      arrange(Date)
    
    x <- xts(
      x = as.matrix(tmp[, c("Close", "Volume")]),
      order.by = tmp$Date
    )
    
    colnames(x) <- c("price", "volume")
    x
  })
  
  names(mts_list) <- stock_names
  
  # 7. 返回结果
  list(
    mts_list    = mts_list,
    stock_names = stock_names,
    true_class  = true_class
  )
}

# 使用
spp <- read_stock_data_len1259("spdata.xlsx")

mts_list    <- spp$mts_list
stock_names <- spp$stock_names
true_class  <- spp$true_clas
###################################spindex
library(readxl)
library(dplyr)
library(quantmod)

# 1. 读取你筛选后的股票数据
dat <- read_excel("spdata.xlsx", sheet = "Filtered_Data") %>%
  mutate(Date = as.Date(Date))

# 2. 取股票数据中的“公共交易日”
# 假设你现在已经只保留了长度为1259的股票
# 这里直接取所有日期并排序
stock_dates <- sort(unique(dat$Date))

length(stock_dates)   # 理论上应为 1259

# 3. 下载 S&P 500 指数 (^GSPC)
getSymbols("^GSPC", src = "yahoo", from = min(stock_dates), to = max(stock_dates), auto.assign = TRUE)

spx <- data.frame(
  Date = as.Date(index(GSPC)),
  SPX_Close = as.numeric(Cl(GSPC))
)

# 4. 按股票日期匹配
spx_match <- data.frame(Date = stock_dates) %>%
  left_join(spx, by = "Date")

# 5. 检查长度与缺失
nrow(spx_match)           # 应为 1259
sum(is.na(spx_match$SPX_Close))

# 如果没有缺失，就说明成功获得长度1259的 SP500 index
head(spx_match)


###############################################clu
n = 1258
omega_vec <- c(0:(n-1))/n
omega_vec <- (1:49)/100
alpha_vec <- c(0.1, 0.3, 0.5, 0.7, 0.9)


##################################task1########################
    ahc <- list()
    ocl <- list()
    osl <- list()
    lpl <- list()
    qcl <- list()
    
    for (k in 1:length(mts_list)) {
      a1 = scale(diff(log(mts_list[[k]]$price))[2:1259])
      a2 = scale(diff(log(mts_list[[k]]$volume))[2:1259])
      
      # ahc[[k]] <- AH_coherence3(a1,a2,omega_vec,alpha_vec,psi=1.345 *c(sd(a1),sd(a2)),bw = 0.01,reflect_order = 2)
      tmp = AH_cross_periodogram(a1,a2,omega_vec,alpha_vec,psi=1.345 *c(sd(a1)))
      ahc[[k]] <- tmp
      
      tmp = AH_cross_periodogram(a1,a2,omega_vec,alpha_vec,psi=0.4)
      qcl[[k]] <- tmp
      
      aa = cbind(a1,a2)
      ocl[[k]] <- smooth.spline(spec.pgram(aa,plot=F, spans=c(3,5))$coh[,1])$y
        
      
      res = matrix(0,49,2)
      res[,1] = smooth.spline( spec.pgram(a1,plot=F)$spec)$y[(1:49)*13]
      res[,2] = smooth.spline( spec.pgram(a2,plot=F)$spec)$y[(1:49)*13]
      osl[[k]] <- res
      
      res = matrix(0,49,2)
      res[,1] = smooth.spline( lap.spec.new2(a1,omega_vec,0.5,intercept=T,type=1,n.cores=1))$y
      res[,2] = smooth.spline( lap.spec.new2(a2,omega_vec,0.5,intercept=T,type=1,n.cores=1))$y
      lpl[[k]] <- res
    }
    
    d_ahc <- matrix(0, length(mts_list), length(mts_list))
    d_dtw <- matrix(0, length(mts_list), length(mts_list))
    d_oc  <- matrix(0, length(mts_list), length(mts_list))
    d_os  <- matrix(0, length(mts_list), length(mts_list))
    d_lp  <- matrix(0, length(mts_list), length(mts_list))
    d_qc  <- matrix(0, length(mts_list), length(mts_list))
    
    for (p in 1:(length(mts_list) - 1)) {
      for (q in (p + 1):length(mts_list)) {
        r1 = Re(ahc[[p]])
        i1 = Im(ahc[[p]])
        r2 = Re(ahc[[q]])
        i2 = Im(ahc[[q]])
        for(i in 1:3){
          r1[i,] = smooth.spline(r1[i,])$y
          r2[i,] = smooth.spline(r2[i,])$y
          i1[i,] = smooth.spline(i1[i,])$y
          i2[i,] = smooth.spline(i2[i,])$y
        }
        
        d_ahc[p, q] <- rmse(sqrt(r1^2+i1^2), sqrt(r2^2+i2^2))
        d_ahc[q, p] <- d_ahc[p, q]

        r1 = Re(qcl[[p]])
        i1 = Im(qcl[[p]])
        r2 = Re(qcl[[q]])
        i2 = Im(qcl[[q]])
        for(i in 1:3){
          r1[i,] = smooth.spline(r1[i,])$y
          r2[i,] = smooth.spline(r2[i,])$y
          i1[i,] = smooth.spline(i1[i,])$y
          i2[i,] = smooth.spline(i2[i,])$y
        }
        
        d_qc[p, q] <- rmse(sqrt(r1^2+i1^2), sqrt(r2^2+i2^2))
        d_qc[q, p] <- d_qc[p, q]
        
        
        b11 <- as.numeric(scale(diff(log(mts_list[[p]]$price))[2:1259]))
        b12 <- as.numeric(scale(diff(log(mts_list[[p]]$volume))[2:1259]))
        b21 <- as.numeric(scale(diff(log(mts_list[[q]]$price))[2:1259]))
        b22 <- as.numeric(scale(diff(log(mts_list[[q]]$volume))[2:1259]))
        w1 = wavelet_feature_bivariate(cbind(b11,b12))
        w2 = wavelet_feature_bivariate(cbind(b21,b22))
        
        
        d_dtw[p, q] <- rmse(w1, w2)
        d_dtw[q, p] <- d_dtw[p, q]

        d_oc[p, q] <- rmse(ocl[[p]], ocl[[q]])
        d_oc[q, p] <- d_oc[p, q]

        d_os[p, q] <- rmse(osl[[p]], osl[[q]])
        d_os[q, p] <- d_os[p, q]

        d_lp[p, q] <- rmse(lpl[[p]], lpl[[q]])
        d_lp[q, p] <- d_lp[p, q]
        print(p)
        }
    }
    d_ahc = as.dist(d_ahc)
    d_dtw = as.dist(d_dtw)
    d_oc = as.dist(d_oc)
    d_os = as.dist(d_os)
    d_lp = as.dist(d_lp)
    d_qc = as.dist(d_qc)
    
    h_ahc = hclust(d_ahc, method = 'ward.D2')
    h_dtw = hclust(d_dtw, method = 'ward.D2')
    h_oc = hclust(d_oc, method = 'ward.D2')
    h_os = hclust(d_os, method = 'ward.D2')
    h_lp = hclust(d_lp, method = 'ward.D2') 
    h_qc = hclust(d_qc, method = 'ward.D2') 
    
    h_ahc = cutree(h_ahc, 2)
    h_dtw = cutree(h_dtw, 2)
    h_oc = cutree(h_oc, 2)
    h_os = cutree(h_os, 2)
    h_lp = cutree(h_lp, 2) 
    h_qc = cutree(h_qc, 2) 
    
    
    tru = c(rep(1,51),rep(2,26))
    res_ahc = cluster.evaluation(h_ahc,tru)
    res_dtw = cluster.evaluation(h_dtw,tru)
    res_oc = cluster.evaluation(h_oc,tru)
    res_os = cluster.evaluation(h_os,tru)
    res_lp = cluster.evaluation(h_lp,tru)
    res_qc = cluster.evaluation(h_qc,tru)
    
    
    res_ahc2 = cluster_similarity(h_ahc,tru)
    res_dtw2 = cluster_similarity(h_dtw,tru)
    res_oc2 = cluster_similarity(h_oc,tru)
    res_os2 = cluster_similarity(h_os,tru)
    res_lp2 = cluster_similarity(h_lp,tru)
    res_qc2 = cluster_similarity(h_qc,tru)
    
res_ahc;res_qc;res_dtw;res_oc;res_os;res_lp
res_ahc2;res_qc2;res_dtw2;res_oc2;res_os2;res_lp2

cluster_count(tru, tru)
cluster_count(tru, h_ahc)
cluster_count(tru, h_qc)
cluster_count(tru, h_dtw)
cluster_count(tru, h_oc)
cluster_count(tru, h_os)
cluster_count(tru, h_lp)


#######################distance matrix
set.panel(2,3)
image(as.matrix(d_ahc),col=tim.colors())
image(as.matrix(d_qc),col=tim.colors())
image(as.matrix(d_dtw),col=tim.colors())
image(as.matrix(d_oc),col=tim.colors())
image(as.matrix(d_os),col=tim.colors())
image(as.matrix(d_lp),col=tim.colors())







##################################
############sp2
tau=seq(0.05,0.95,by=0.02)
data = read.csv('sp.csv')
data = data$Close[14540:22103]
data = diff(log(data))
n <- length(data)
freq <- c(0:(n - 1)) / n 
freq <- freq[freq>0 & freq <0.025]

ah = Re(t(AH_cross_periodogram(data,data,freq,tau,psi=1.345 *sd(data))))
pg = (1/length(data))*(abs(fft(data)[2:190]))^2
pgsmo = smooth.spline(pg,spar=0.8)$y
ahsmo = ah
for(i in 1:46){
  ahsmo[,i] = smooth.spline(ah[,i],cv=T)$y
}
ep = ah
epsmo = ahsmo


#1

par(mar=c(3,3,1.5,1.5),mgp=c(2,0.5,0)) 
layout_matrix <- matrix(c(1, 1, 2, 3, 4, 5), nrow = 2, byrow = TRUE)
layout(mat = layout_matrix, widths = c(1, 1,1))
plot((1:7563)/252+1986, data ,type='l',xaxt="n",yaxt="n",xlab='',ylab='',ylim=c(-0.1,0.113), xlim = c(1986,2016))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab="Year",'Daily log return', line=2, cex.lab=1.2)
title(main = expression('(a) SP500 log returns'))
grid()
lines((1:7563)/252+1986, 0.016+0.007*sin((1:7563)/410 -0.5),col='blue')
lines((1:7563)/252+1986, -0.016-0.007*sin((1:7563)/410 -0.5),col='blue')
legend("top", c('Daily log return','10-year cycle'),inset = 0.01,
       lty=c(1, 1),  col=c( "black", "blue"),
       seg.len=2,bty='n')

#2
plot((1:189)/7560, pg/sum(pg),lty = 1, type='l', col='black', xlab='', ylab='',xaxt='n',yaxt='n',ylim=c(0,0.18))
grid()
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab=expression(omega / (2*pi)),ylab="", line=1.8, cex.lab=1.2)
title(main = expression('(b) Ordinary periodogram'))

plot((1:189)/7560, ep[,4]/sum(ep[,4]),lty = 1, type='l', col='black', xlab='', ylab='',xaxt='n',yaxt='n',ylim=c(0,0.18))
grid()
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab=expression(omega / (2*pi)),ylab="", line=1.8, cex.lab=1.2)
text(22/3000, 0.14 ,'10-year cycle')
title(main = expression('(c) AH periodogram ('~alpha == 0.1~')'))

plot((1:189)/7560, ep[,23]/sum(ep[,23]),lty = 1, type='l', col='black', xlab='', ylab='',xaxt='n',yaxt='n',ylim=c(0,0.18))
grid()
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab=expression(omega / (2*pi)),ylab="", line=1.8, cex.lab=1.2)
title(main = expression('(d) AH periodogram ('~alpha == 0.5~')'))

plot((1:189)/7560, ep[,44]/sum(ep[,44]),lty = 1, type='l', col='black', xlab='', ylab='',xaxt='n',yaxt='n',ylim=c(0,0.18))
grid()
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab=expression(omega / (2*pi)),ylab="", line=1.8, cex.lab=1.2)
text(22/3000, 0.14 ,'10-year cycle')
title(main = expression('(e) AH periodogram ('~alpha == 0.9~')'))


plot_stock_dendrogram4 <- function(hc,
                                   stock_names,
                                   true_labels,
                                   cluster_assign,
                                   main = "Hierarchical Clustering Dendrogram",
                                   ylab = "Height",
                                   cex = 0.9,
                                   hang = -1,
                                   lwd = 2,
                                   legend_pos = "topright") {
  if (!inherits(hc, "hclust")) {
    stop("hc must be an hclust object.")
  }
  if (!requireNamespace("dendextend", quietly = TRUE)) {
    stop('Please install package "dendextend": install.packages("dendextend")')
  }
  
  stock_names    <- as.character(stock_names)
  true_labels    <- as.character(true_labels)
  cluster_assign <- as.character(cluster_assign)
  
  n <- length(stock_names)
  if (length(true_labels) != n || length(cluster_assign) != n) {
    stop("stock_names, true_labels, and cluster_assign must have the same length.")
  }
  if (length(hc$order) != n) {
    stop("Length of stock_names must match the number of leaves in hc.")
  }
  if (!all(true_labels %in% c("1", "2"))) {
    stop("true_labels must only contain 1 and 2.")
  }
  if (!all(cluster_assign %in% c("1", "2"))) {
    stop("cluster_assign must only contain 1 and 2.")
  }
  
  # -------- 颜色映射 --------
  # x轴标签颜色：1红 2蓝
  label_col_map <- c("1" = "red", "2" = "blue")
  
  # 分支颜色：1浅红 2浅蓝
  branch_col_map <- c("2" = "#F4A3A3", "1" = "#9EC9FF")
  
  # -------- 设置标签 --------
  hc$labels <- stock_names
  dend <- as.dendrogram(hc)
  
  # x轴标签按真实类别着色
  label_cols <- label_col_map[true_labels]
  names(label_cols) <- stock_names
  
  dend <- dendextend::set(
    dend,
    "labels_col",
    value = label_cols[labels(dend)]
  )
  dend <- dendextend::set(dend, "labels_cex", cex)
  
  # 分支按聚类结果上色
  # 注意：clusters 必须按 dendrogram 标签顺序排列
  clusters_in_dend_order <- cluster_assign[match(labels(dend), stock_names)]
  
  dend <- dendextend::color_branches(
    dend,
    clusters = clusters_in_dend_order,
    col = unname(branch_col_map[c("1", "2")])
  )
  
  dend <- dendextend::set(dend, "branches_lwd", lwd)
  
  # -------- 作图 --------
  plot(dend, main = main, ylab = ylab, hang = hang)
  
  # -------- 图例 --------
  legend(legend_pos,
         legend = c("Financial", "Utilities",'Clu 1','Clu 2'),
         col = c("red", "blue","#F4A3A3", "#9EC9FF"),
         pch = 15,
         pt.cex = 1.2,
         bty = "n",
         cex = 1)
}

resahc = cutree(h_ahc,2)
resqc = cutree(h_qc,2)
resdtw = cutree(h_dtw,2)
resoc = cutree(h_oc,2)
resos = cutree(h_os,2)
reslp = cutree(h_lp,2)


par(mar=c(3,3,1.5,1.5),mgp=c(2,0.5,0)) 
set.panel(3,1)
plot_stock_dendrogram4(h_ahc, stock_names, tru, resahc,main='Dendrogram: AHC')
plot_stock_dendrogram4(h_qc, stock_names, tru, resqc,main='Dendrogram: QC')
plot_stock_dendrogram4(h_dtw, stock_names, tru, resdtw, main='Dendrogram: WLT')
plot_stock_dendrogram4(h_oc, stock_names, tru, resoc,main='Dendrogram: OC')
plot_stock_dendrogram4(h_os, stock_names, tru, resos,main='Dendrogram: OS')
plot_stock_dendrogram4(h_lp, stock_names, tru, reslp,,main='Dendrogram: LS')
