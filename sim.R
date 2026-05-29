source('fnah.R')
library(fields)
library(fGarch)
library(dtw)
library(quantreg)
library(clusteval)
library(TSclust)
library(waveslim)
#####################loss
rho_ah <- function(u, alpha, psi) {
  w <- abs(alpha - (u < 0))   # asymmetry weight |α - I(u<0)|
  
  ifelse(abs(u) <= psi,
         w * 0.5 * u^2,
         w * psi * (abs(u) - 0.5 * psi))
}

# Plot
u <- seq(-6, 6, length=400)
par(mar=c(3,3,1.5,1.5),mgp=c(2,0.5,0)) 

par(mfrow=c(1,2))
plot(u, rho_ah(u, alpha=0.25, psi=1), type="l", lwd=1.5,xaxt="n",yaxt="n", col=1, ylab="", xlab="",ylim=c(0,5),
     main = expression('Varying'~alpha~ '('~delta~'= 1)'))
lines(u, rho_ah(u, alpha=0.5, psi=1), col=2, lwd=1.5)
lines(u, rho_ah(u, alpha=0.75, psi=1), col=4, lwd=1.5)
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab = expression('u'),ylab='Loss', line=1.8, cex.lab=1.2)
legend("top", legend=c(expression(alpha~'= 0.25'),expression(alpha~'= 0.5'),expression(alpha~'= 0.75')),
       col=c(1,2,4), lwd=1.5,bty='n')
grid()

plot(u, rho_ah(u, alpha=0.25, psi=0.25), type="l", lwd=1.5, xaxt="n",yaxt="n",col=1, ylab="", xlab="",ylim=c(0,5)
     ,main = expression('Varying'~delta~ '('~alpha~'= 0.25)'))
lines(u, rho_ah(u, alpha=0.25, psi=1), col=2, lwd=1.5)
lines(u, rho_ah(u, alpha=0.25, psi=2), col=4, lwd=1.5)
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab = expression('u'),ylab='Loss', line=1.8, cex.lab=1.2)
legend("top", legend=c(expression(delta~'= 0.25'),expression(delta~'= 1'),expression(delta~'= 2')),
       col=c(1,2,4), lwd=1.5,bty='n')
grid()


#############################sim1
n <- 200
omega_vec <- seq(0.02, 0.48, by = 0.02)
alpha_vec <- c(0.1, 0.5, 0.9)

coh1 = 0 
coh2 = 0 
coh3 = 0
oc1=0
oc2=0
oc3=0

kk= 1000
for(i in 1:kk){
  y1 <- gen_p1(200)
  y2 <- gen_p2(200)
  y3 <- gen_p3(200)
  coh1 = coh1 + AH_coherence(y1[, 1], y1[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y1[, 1]), bw = 0.05)/kk
  coh2 = coh2 + AH_coherence(y2[, 1], y2[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y2[, 1]), bw = 0.05)/kk
  coh3 = coh3 + AH_coherence(y3[, 1], y3[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y3[, 1]), bw = 0.05)/kk
  oc1 = oc1 + spec.pgram(y1,span=c(7,7),plot=F)$coh[,1]/kk
  oc2 = oc2 + spec.pgram(y2,span=c(7,7),plot=F)$coh[,1]/kk
  oc3 = oc3 + spec.pgram(y3,span=c(7,7),plot=F)$coh[,1]/kk
  
  print(i)
}

par(mar=c(3,3,1.5,1.5),mgp=c(2,0.5,0)) 
set.panel(1,4)

plot((2:99)/200,oc1[2:99],ylim=c(0,1), lwd=1.5, type='l',xlab='',ylab='',col=2,xaxt='n',yaxt='n',xlim=c(0,0.5))
lines((2:99)/200,oc2[2:99],col=1,lwd=1.5,)
lines((2:99)/200,oc3[2:99],col=4,lwd=1.5)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('OC'))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 2','Model 3'),
       lty = 1.5,bty='n',
       col = c(2,1,4) ,inset = 0.01)


plot(omega_vec, coh1[1,],ylim=c(0,1), type='l',lwd=1.5,xlab='',ylab='',col=4,xaxt='n',yaxt='n',xlim=c(0,0.5))
lines(omega_vec,coh2[1,],col=1,lwd=1.5)
lines(omega_vec,coh3[1,],col=2,lwd=1.5)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('AHC: '~alpha == 0.1))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 2','Model 3'),
       lty = 1.5,bty='n',
       col = c(4,1,2) ,inset = 0.01)


plot(omega_vec,coh1[2,],ylim=c(0,1),type='l',lwd=1.5, xlab='',ylab='',col=4,xaxt='n',yaxt='n',xlim=c(0,0.5))
lines(omega_vec,coh2[2,],col=1,lwd=1.5)
lines(omega_vec,coh3[2,],col=2,lwd=1.5)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('AHC: '~alpha == 0.5))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 2','Model 3'),
       lty = 1.5,bty='n',
       col = c(4,1,2) ,inset = 0.01)


plot(omega_vec,coh1[3,],ylim=c(0,1),lwd=1.5, type='l',xlab='',ylab='',col=4,xaxt='n',yaxt='n',xlim=c(0,0.5))
lines(omega_vec,coh2[3,],col=1,lwd=1.5)
lines(omega_vec,coh3[3,],col=2,lwd=1.5)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('AHC: '~alpha == 0.9))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 2','Model 3'),
       lty = 1.5,bty='n',
       col = c(4,1,2) ,inset = 0.01)

##############hidden
b0 = 1
b1 = 3
b2 = 0
omega0 = 2*pi*0.02
omega1 = 2*pi*0.4
omegac = 2*pi*0.25
r = 0.6   
n = 200
tau = 0.8
at = b0 + b1*cos(omega0*(1:n)) + b2*sin(omega1*(1:n))

coh1 = 0 
coh2 = 0 
oc1=0
oc2=0

omega_vec <- c(0:(n-1))/n
omega_vec <- omega_vec[omega_vec>0 & omega_vec <0.5]
alpha_vec = c(0.1,0.5,0.9)

kk= 2000
task11 <- function(n, clu = 1, burn_in = 200) {
  if (!clu %in% 1:3) stop("For task1, 'clu' must be 1, 2, or 3.")
  
  total_n <- n + burn_in
  Y <- matrix(0, nrow = total_n, ncol = 3)
  eps <- matrix(rnorm(3 * total_n), nrow = total_n, ncol = 3)
  
  if (clu == 1) {
    Y <- eps
  }
  
  if (clu == 2) {
    A <- matrix(c(
      0.3,  0.2,  0.0,
      0.1,  0.1,  0.3,
      0.0, -0.5,  0.7
    ), nrow = 3, byrow = TRUE)
    
    for (t in 2:total_n) {
      Y[t, ] <- as.numeric(A %*% Y[t - 1, ] + eps[t, ])
    }
  }
  
  if (clu == 3) {
    A <- matrix(c(
      0.6,  0.5,  0.0,
      -0.2, -0.2,  0.3,
      0.0, -0.5,  0.7
    ), nrow = 3, byrow = TRUE)
    
    for (t in 2:total_n) {
      Y[t, ] <- as.numeric(A %*% Y[t - 1, ] + eps[t, ])
    }
  }
  
  Y <- Y[(burn_in + 1):total_n, , drop = FALSE]
  colnames(Y) <- paste0("Y", 1:3)
  Y
}
for(i in 1:kk){
  y1 <- task1(n = 200,clu = 2)
  y2 <- task1(n = 200,clu = 2)
  
  for(j in 1:3){
    y2[,j] = y1[,j]*at
  }
  coh1 = coh1 + AH_coherence(y1[, 1], y1[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y1[, 1]), bw = 0.01)/kk
  coh2 = coh2 + AH_coherence(y2[, 1], y2[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y2[, 1]), bw = 0.01)/kk
  oc1 = oc1 + spec.pgram(y1,span=c(7,7),plot=F)$coh[,1]/kk
  oc2 = oc2 + spec.pgram(y2,span=c(7,7),plot=F)$coh[,1]/kk
  print(i)
}


par(mar=c(3,3,2,1),mgp=c(2,0.5,0)) 
layout_matrix <- matrix(c(1, 1, 2, 2, 3, 4,5,6), nrow =2, byrow = TRUE)
layout(mat = layout_matrix, widths = c(1, 1 ,1, 1))

y1 <- task11(n=200,clu=2)
plot( y1[,1], type='l',xlab='',ylab='',xaxt='n',yaxt='n',ylim=c(-8,8))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(main = expression("Time series"),line=1)
title(xlab = "t", line = 1.8,cex.lab=1.2) 

y1[,1] =y1[,1]*at
plot( y1[,1], type='l',xlab='',ylab='',xaxt='n',yaxt='n',ylim=c(-8,8))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(main = expression("Time series with hidden coherence"),line=1)
title(xlab = "t", line = 1.8, cex.lab=1.2) 
lines(-2*cos( 2*pi*0.02*((1:200)) )-2.5 ,col=4)
lines(2*cos( 2*pi*0.02*((1:200)) )+2.5 ,col=4)


plot((2:99)/200,oc1[2:99],col=4,ylim=c(0,1), lwd=1.5, type='l',xlab='',ylab='',xaxt='n',yaxt='n',xlim=c(0,0.5))
lines((2:99)/200,oc2[2:99],col=2,lwd=1.5,)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('OC'))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 3'),
       lty = 1.5,bty='n',
       col = c(4,2) ,inset = 0.01)


plot(omega_vec,coh1[1,],ylim=c(0,1),type='l',lwd=1.5, xlab='',ylab='',col=4,xaxt='n',yaxt='n',xlim=c(0,0.5))
lines(omega_vec,coh2[1,],col=2,lwd=1.5)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('AHC: '~alpha == 0.1))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 3'),
       lty = 1.5,bty='n',
       col = c(4,2) ,inset = 0.01)


plot(omega_vec,coh1[2,],ylim=c(0,1),type='l',lwd=1.5, xlab='',ylab='',col=4,xaxt='n',yaxt='n',xlim=c(0,0.5))
lines(omega_vec,coh2[2,],col=2,lwd=1.5)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('AHC: '~alpha == 0.5))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 3'),
       lty = 1.5,bty='n',
       col = c(4,2) ,inset = 0.01)


plot(omega_vec,coh1[3,],ylim=c(0,1),lwd=1.5, type='l',xlab='',ylab='',col=4,xaxt='n',yaxt='n',xlim=c(0,0.5))
lines(omega_vec,coh2[3,],col=2,lwd=1.5)
title(xlab=expression(omega / (2*pi)),ylab="Coherence", line=1.8, cex.lab=1.2)
title(main = expression('AHC: '~alpha == 0.9))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
legend(x = 'topright', 
       legend = c('Model 1','Model 3'),
       lty = 1.5,bty='n',
       col = c(4,2) ,inset = 0.01)


###############image
omega_vec <- seq(0.01, 0.49, by = 0.01)
alpha_vec <- seq(0.05, 0.95, by = 0.02)

imcoh1 = 0 
imcoh2 = 0 
imcoh3 = 0

kk = 1000
for(i in 1:kk){
  y1 <- gen_p1(200)
  y2 <- gen_p2(200)
  y3 <- gen_p3(200)
  imcoh1 = imcoh1 + AH_coherence(y1[, 1], y1[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y1[, 1]), bw = 0.05)/kk
  imcoh2 = imcoh2 + AH_coherence(y2[, 1], y2[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y2[, 1]), bw = 0.05)/kk
  imcoh3 = imcoh3 + AH_coherence(y3[, 1], y3[, 2], omega_vec, alpha_vec, psi = 1.345*sd(y3[, 1]), bw = 0.05)/kk
  
  print(i)
}

par(mar=c(3,3,1.5,1.5),mgp=c(2,0.5,0)) 
set.panel(1,3)

image(omega_vec, alpha_vec, z=t(imcoh1), xaxt='n',yaxt='n',xlab='',ylab='',xlim=c(0,0.5),
      col = tim.colors(), main=expression('Model 1'))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab=expression(omega / (2*pi)),ylab=expression(~ alpha), line=1.8, cex.lab=1.2)

image(omega_vec, alpha_vec, z=t(imcoh2), xaxt='n',yaxt='n',xlab='',ylab='',xlim=c(0,0.5),
      col = tim.colors(), main=expression('Model 2'))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab=expression(omega / (2*pi)),ylab=expression(~ alpha), line=1.8, cex.lab=1.2)

image(omega_vec, alpha_vec, z=t(imcoh3), xaxt='n',yaxt='n',xlab='',ylab='',xlim=c(0,0.5),
      col = tim.colors(), main=expression('Model 3'))
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
title(xlab=expression(omega / (2*pi)),ylab=expression(~ alpha), line=1.8, cex.lab=1.2)


######################clustering
n = 200
 omega_vec <- seq(0.01, 0.49, by = 0.01)
alpha_vec <- c(0.1, 0.3, 0.5, 0.7, 0.9)
kk = 100

##################################task1########################
set.seed(1)
for(ctb in 1:1){
  res_ahc = 0 #sim
  res_dtw = 0
  res_oc = 0
  res_os = 0
  res_lp = 0
  res_qc = 0
  
  res_ahc2 = 0 #ari
  res_dtw2 = 0
  res_oc2 = 0
  res_os2 = 0
  res_lp2 = 0
  res_qc2 = 0
  
  ahcc = list()
  occ = list()
  
  for(i in 1:kk){
    data <- list()
    for (j in 1:10) {
      data[[j]]      <- task1(n, clu = 1)
      data[[j+10 ]] <- task1(n, clu = 2)
      data[[j + 20]] <- task1(n, clu = 3)
    }
    
   
    d_ahc <- matrix(0, length(data), length(data))
    d_dtw <- matrix(0, length(data), length(data))
    d_oc  <- matrix(0, length(data), length(data))
    d_os  <- matrix(0, length(data), length(data))
    d_lp  <- matrix(0, length(data), length(data))
    d_qc  <- matrix(0, length(data), length(data))
    
    n_series <- length(data)
    
    ahc <- list()
    ocl <- list()
    osl <- list()
    lpl <- list()
    qcl <- list()    
    for (k in 1:n_series) {
      ahc[[k]] <- AH_coherence_mat(
        data[[k]],
        omega_vec,
        alpha_vec,
        psi = 1.345 * sd(data[[k]][, 1]),
        bw = 0.03,
        reflect_order = 2
      )
      
      qcl[[k]] <- AH_coherence_mat(
        data[[k]],
        omega_vec,
        alpha_vec,
        psi = 1e-10 * sd(data[[k]][, 1]),
        bw = 0.03,
        reflect_order = 2
      )
      
      ocl[[k]] <- oc(data[[k]], spans = c(2, 3.5))
      osl[[k]] <- os(data[[k]])
      lpl[[k]] <- lp(data[[k]])
    }
    
    ahcc[[i]] = ahc
    occ[[i]] = ocl
    qcc[[i]] = qcl
    
    for (p in 1:(n_series - 1)) {
      for (q in (p + 1):n_series) {
        d_ahc[p, q] <- mse_mat(ahc[[p]], ahc[[q]])
        d_ahc[q, p] <- d_ahc[p, q]
        
        d_qc[p, q] <- mse_mat(qcl[[p]], qcl[[q]])
        d_qc[q, p] <- d_qc[p, q]
        
        d_dtw[p, q] <- rmse(wavelet_feature_matrix(data[[p]]),wavelet_feature_matrix(data[[q]]))
        d_dtw[q, p] <- d_dtw[p, q]
        
        d_oc[p, q] <- mse_mat(ocl[[p]], ocl[[q]])
        d_oc[q, p] <- d_oc[p, q]
        
        d_os[p, q] <- mse_mat(osl[[p]], osl[[q]])
        d_os[q, p] <- d_os[p, q]
        
        d_lp[p, q] <- mse_mat(lpl[[p]], lpl[[q]])
        d_lp[q, p] <- d_lp[p, q]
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
    
    
    h_ahc = cutree(h_ahc, 3)
    h_dtw = cutree(h_dtw, 3)
    h_oc = cutree(h_oc, 3)
    h_os = cutree(h_os, 3)
    h_lp = cutree(h_lp, 3) 
    h_qc = cutree(h_qc, 3) 
    
    
    tru = c(rep(1,10),rep(2,10),rep(3,10))
    res_ahc = res_ahc + cluster.evaluation(h_ahc,tru)/kk
    res_dtw = res_dtw + cluster.evaluation(h_dtw,tru)/kk
    res_oc = res_oc + cluster.evaluation(h_oc,tru)/kk
    res_os = res_os + cluster.evaluation(h_os,tru)/kk
    res_lp = res_lp + cluster.evaluation(h_lp,tru)/kk
    res_qc = res_qc + cluster.evaluation(h_qc,tru)/kk
    
    
    res_ahc2 = res_ahc2 + cluster_similarity(h_ahc,tru)/kk
    res_dtw2 = res_dtw2 + cluster_similarity(h_dtw,tru)/kk
    res_oc2 = res_oc2 + cluster_similarity(h_oc,tru)/kk
    res_os2 = res_os2 + cluster_similarity(h_os,tru)/kk
    res_lp2 = res_lp2 + cluster_similarity(h_lp,tru)/kk
    res_qc2 = res_qc2 + cluster_similarity(h_qc,tru)/kk
    
    print(i)
  }}
  
##################################task2########################
set.seed(1)
for(ctb in 1:1){
  res_ahc = 0 #sim
  res_dtw = 0
  res_oc = 0
  res_os = 0
  res_lp = 0
  res_qc = 0
  
  res_ahc2 = 0 #ari
  res_dtw2 = 0
  res_oc2 = 0
  res_os2 = 0
  res_lp2 = 0
  res_qc2 = 0
  
  ahcc = list()
  occ = list()
  qcc = list()
  
  for(i in 1:kk){
    data <- list()
    at = 1.5 + 1.5*cos(2*pi*0.02*(1:n)) 
    for (j in 1:10) {
      data[[j]]      <- task1(n, clu = 2)
      data[[j + 10]] <- task1(n, clu = 3)
      data[[j + 20]] <- task1(n, clu = 2)
      for(jj in 1:3){
        data[[j + 20]][,jj] =  data[[j + 20]][,jj]*at
      }
    }
    
    
    d_ahc <- matrix(0, length(data), length(data))
    d_dtw <- matrix(0, length(data), length(data))
    d_oc  <- matrix(0, length(data), length(data))
    d_os  <- matrix(0, length(data), length(data))
    d_lp  <- matrix(0, length(data), length(data))
    d_qc  <- matrix(0, length(data), length(data))
    
    n_series <- length(data)
    
    ahc <- list()
    ocl <- list()
    osl <- list()
    lpl <- list()
    qcl <- list()    
    for (k in 1:n_series) {
      ahc[[k]] <- AH_coherence_mat(
        data[[k]],
        omega_vec,
        alpha_vec,
        psi = 1.345 * sd(data[[k]][, 1]),
        bw = 0.03,
        reflect_order = 2
      )
      
      qcl[[k]] <- AH_coherence_mat(
        data[[k]],
        omega_vec,
        alpha_vec,
        psi = 1e-10 * sd(data[[k]][, 1]),
        bw = 0.03,
        reflect_order = 2
      )
      
      ocl[[k]] <- oc(data[[k]], spans = c(2, 3.5))
      osl[[k]] <- os(data[[k]])
      lpl[[k]] <- lp(data[[k]])
    }
    
    ahcc[[i]] = ahc
    occ[[i]] = ocl
    qcc[[i]] = qcl
    
    for (p in 1:(n_series - 1)) {
      for (q in (p + 1):n_series) {
        d_ahc[p, q] <- mse_mat(ahc[[p]], ahc[[q]])
        d_ahc[q, p] <- d_ahc[p, q]
        
        d_qc[p, q] <- mse_mat(qcl[[p]], qcl[[q]])
        d_qc[q, p] <- d_qc[p, q]
        
        d_dtw[p, q] <- rmse(wavelet_feature_matrix(data[[p]]),wavelet_feature_matrix(data[[q]]))
        d_dtw[q, p] <- d_dtw[p, q]
        
        d_oc[p, q] <- mse_mat(ocl[[p]], ocl[[q]])
        d_oc[q, p] <- d_oc[p, q]
        
        d_os[p, q] <- mse_mat(osl[[p]], osl[[q]])
        d_os[q, p] <- d_os[p, q]
        
        d_lp[p, q] <- mse_mat(lpl[[p]], lpl[[q]])
        d_lp[q, p] <- d_lp[p, q]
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
    
    
    h_ahc = cutree(h_ahc, 3)
    h_dtw = cutree(h_dtw, 3)
    h_oc = cutree(h_oc, 3)
    h_os = cutree(h_os, 3)
    h_lp = cutree(h_lp, 3) 
    h_qc = cutree(h_qc, 3) 
    
    
    tru = c(rep(1,10),rep(2,10),rep(3,10))
    res_ahc = res_ahc + cluster.evaluation(h_ahc,tru)/kk
    res_dtw = res_dtw + cluster.evaluation(h_dtw,tru)/kk
    res_oc = res_oc + cluster.evaluation(h_oc,tru)/kk
    res_os = res_os + cluster.evaluation(h_os,tru)/kk
    res_lp = res_lp + cluster.evaluation(h_lp,tru)/kk
    res_qc = res_qc + cluster.evaluation(h_qc,tru)/kk
    
    
    res_ahc2 = res_ahc2 + cluster_similarity(h_ahc,tru)/kk
    res_dtw2 = res_dtw2 + cluster_similarity(h_dtw,tru)/kk
    res_oc2 = res_oc2 + cluster_similarity(h_oc,tru)/kk
    res_os2 = res_os2 + cluster_similarity(h_os,tru)/kk
    res_lp2 = res_lp2 + cluster_similarity(h_lp,tru)/kk
    res_qc2 = res_qc2 + cluster_similarity(h_qc,tru)/kk
    
    print(i)
  }}


##################################task3########################
set.seed(1)
for(ctb in 1:1){
  res_ahc = 0 #sim
  res_dtw = 0
  res_oc = 0
  res_os = 0
  res_lp = 0
  res_qc = 0
  
  res_ahc2 = 0 #ari
  res_dtw2 = 0
  res_oc2 = 0
  res_os2 = 0
  res_lp2 = 0
  res_qc2 = 0
  
  ahcc = list()
  occ = list()
  
  for(i in 1:kk){
    data <- list()
    
    for (j in 1:10) {
      data[[j]]      <- task3(n, clu = 1)
      data[[j + 10]] <- task3(n, clu = 2)
      # data[[j + 20]] <- task3(n, clu = 3)
      data[[j + 20]] <- task3(n, clu = 4)
    }
    
    d_ahc <- matrix(0, length(data), length(data))
    d_dtw <- matrix(0, length(data), length(data))
    d_oc  <- matrix(0, length(data), length(data))
    d_os  <- matrix(0, length(data), length(data))
    d_lp  <- matrix(0, length(data), length(data))
    d_qc  <- matrix(0, length(data), length(data))
    
    n_series <- length(data)
    
    ahc <- list()
    ocl <- list()
    osl <- list()
    lpl <- list()
    qcl <- list()    
    for (k in 1:n_series) {
      ahc[[k]] <- AH_coherence_mat(
        data[[k]],
        omega_vec,
        alpha_vec,
        psi = 1.345 * sd(data[[k]][, 1]),
        bw = 0.03,
        reflect_order = 2
      )
      
      qcl[[k]] <- AH_coherence_mat(
        data[[k]],
        omega_vec,
        alpha_vec,
        psi = 1e-10 * sd(data[[k]][, 1]),
        bw = 0.03,
        reflect_order = 2
      )
      
      ocl[[k]] <- oc(data[[k]], spans = c(2, 3.5))
      osl[[k]] <- os(data[[k]])
      lpl[[k]] <- lp(data[[k]])
    }
    
    ahcc[[i]] = ahc
    occ[[i]] = ocl
    qcc[[i]] = qcl
    
    for (p in 1:(n_series - 1)) {
      for (q in (p + 1):n_series) {
        d_ahc[p, q] <- mse_mat(ahc[[p]], ahc[[q]])
        d_ahc[q, p] <- d_ahc[p, q]
        
        d_qc[p, q] <- mse_mat(qcl[[p]], qcl[[q]])
        d_qc[q, p] <- d_qc[p, q]
        
        d_dtw[p, q] <- rmse(wavelet_feature_matrix(data[[p]]),wavelet_feature_matrix(data[[q]]))
        d_dtw[q, p] <- d_dtw[p, q]
        
        d_oc[p, q] <- mse_mat(ocl[[p]], ocl[[q]])
        d_oc[q, p] <- d_oc[p, q]
        
        d_os[p, q] <- mse_mat(osl[[p]], osl[[q]])
        d_os[q, p] <- d_os[p, q]
        
        d_lp[p, q] <- mse_mat(lpl[[p]], lpl[[q]])
        d_lp[q, p] <- d_lp[p, q]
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
    
    
    h_ahc = cutree(h_ahc, 3)
    h_dtw = cutree(h_dtw, 3)
    h_oc = cutree(h_oc, 3)
    h_os = cutree(h_os, 3)
    h_lp = cutree(h_lp, 3) 
    h_qc = cutree(h_qc, 3) 
    
    
    tru = c(rep(1,10),rep(2,10),rep(3,10))
    res_ahc = res_ahc + cluster.evaluation(h_ahc,tru)/kk
    res_dtw = res_dtw + cluster.evaluation(h_dtw,tru)/kk
    res_oc = res_oc + cluster.evaluation(h_oc,tru)/kk
    res_os = res_os + cluster.evaluation(h_os,tru)/kk
    res_lp = res_lp + cluster.evaluation(h_lp,tru)/kk
    res_qc = res_qc + cluster.evaluation(h_qc,tru)/kk
    
    
    res_ahc2 = res_ahc2 + cluster_similarity(h_ahc,tru)/kk
    res_dtw2 = res_dtw2 + cluster_similarity(h_dtw,tru)/kk
    res_oc2 = res_oc2 + cluster_similarity(h_oc,tru)/kk
    res_os2 = res_os2 + cluster_similarity(h_os,tru)/kk
    res_lp2 = res_lp2 + cluster_similarity(h_lp,tru)/kk
    res_qc2 = res_qc2 + cluster_similarity(h_qc,tru)/kk
    
    print(i)
  }}



res_ahc;res_qc;res_oc;res_os;res_lp
res_ahc2;res_qc2;res_oc2;res_os2;res_lp2



