k = 1000
n = 200
set.seed(1)
tau = c(0.1,0.5,0.9)
freq = (1:49)/100

asqp05 = 0
asqp05_1_20 = 0
asqp05_1_30 = 0
asqp05_1_40 = 0

asqp10 = 0
asqp10_1_20 = 0
asqp10_1_30 = 0
asqp10_1_40 = 0

asqp15 = 0
asqp15_1_20 = 0
asqp15_1_30 = 0
asqp15_1_40 = 0

apg = 0
apg_1_20 = 0
apg_1_30 = 0
apg_1_40 = 0

aqp = 0
aqp_1_20 = 0
aqp_1_30 = 0
aqp_1_40 = 0

asqp05_2_20 = 0
asqp05_2_30 = 0
asqp05_2_40 = 0

asqp10_2_20 = 0
asqp10_2_30 = 0
asqp10_2_40 = 0

asqp15_2_20 = 0
asqp15_2_30 = 0
asqp15_2_40 = 0

apg_2_20 = 0
apg_2_30 = 0
apg_2_40 = 0

aqp_2_20 = 0
aqp_2_30 = 0
aqp_2_40 = 0

asqp05_3_20 = 0
asqp05_3_30 = 0
asqp05_3_40 = 0

asqp10_3_20 = 0
asqp10_3_30 = 0
asqp10_3_40 = 0

asqp15_3_20 = 0
asqp15_3_30 = 0
asqp15_3_40 = 0

apg_3_20 = 0
apg_3_30 = 0
apg_3_40 = 0

aqp_3_20 = 0
aqp_3_30 = 0
aqp_3_40 = 0

msem = matrix(0,9,5)
for (i in 1:k){
  zt = task1(n=200, clu = 2)
  yt = zt
  yt_1_20 = yt
  yt_1_30 = yt
  yt_1_40 = yt
  for(j in 1:3){
  yt_1_20[,j] = type1(yt[,j], 20*sd(yt))
  yt_1_30[,j] = type1(yt[,j], 30*sd(yt))
  yt_1_40[,j] = type1(yt[,j], 40*sd(yt))}

  sqp05 = AH_coherence_mat(zt,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_1_20 = AH_coherence_mat(yt_1_20,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_1_30 = AH_coherence_mat(yt_1_30,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_1_40 = AH_coherence_mat(yt_1_40,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  
  sqp10 = AH_coherence_mat(zt,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_1_20 = AH_coherence_mat(yt_1_20,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_1_30 = AH_coherence_mat(yt_1_30,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_1_40 = AH_coherence_mat(yt_1_40,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  
  sqp15 = AH_coherence_mat(zt,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_1_20 = AH_coherence_mat(yt_1_20,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_1_30 = AH_coherence_mat(yt_1_30,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_1_40 = AH_coherence_mat(yt_1_40,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  
  
  pg = oc(zt, spans = c(2, 3))
  pg_1_20 = oc(yt_1_20, spans = c(2, 3))
  pg_1_30 = oc(yt_1_30, spans = c(2, 3))
  pg_1_40 = oc(yt_1_40, spans = c(2, 3))
  
  
  qp = AH_coherence_mat2(zt,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_1_20 = AH_coherence_mat2(yt_1_20,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_1_30 = AH_coherence_mat2(yt_1_30,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_1_40 = AH_coherence_mat2(yt_1_40,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  
  
  msem[1,1] = msem[1,1]+rmse(sqp05_1_20,sqp05)
  msem[1,2] = msem[1,2]+rmse(sqp10_1_20,sqp10)
  msem[1,3] = msem[1,3]+rmse(sqp15_1_20,sqp15)
  msem[1,4] = msem[1,4]+rmse(qp_1_20,qp)
  msem[1,5] = msem[1,5]+rmse(pg_1_20,pg)
  
  msem[2,1] = msem[2,1]+rmse(sqp05_1_30,sqp05)
  msem[2,2] = msem[2,2]+rmse(sqp10_1_30,sqp10)
  msem[2,3] = msem[2,3]+rmse(sqp15_1_30,sqp15)
  msem[2,4] = msem[2,4]+rmse(qp_1_30,qp)
  msem[2,5] = msem[2,5]+rmse(pg_1_30,pg)
  
  msem[3,1] = msem[3,1]+rmse(sqp05_1_40,sqp05)
  msem[3,2] = msem[3,2]+rmse(sqp10_1_40,sqp10)
  msem[3,3] = msem[3,3]+rmse(sqp15_1_40,sqp15)
  msem[3,4] = msem[3,4]+rmse(qp_1_40,qp)
  msem[3,5] = msem[3,5]+rmse(pg_1_40,pg)
  
  yt_2_20 = yt
  yt_2_30 = yt
  yt_2_40 = yt
  for(j in 1:3){
    yt_2_20[,j] = type2(yt[,j], 10*sd(yt),5)
    yt_2_30[,j] = type2(yt[,j], 15*sd(yt),5)
    yt_2_40[,j] = type2(yt[,j], 20*sd(yt),5)}

  
  sqp05 = AH_coherence_mat(zt,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_2_20 = AH_coherence_mat(yt_2_20,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_2_30 = AH_coherence_mat(yt_2_30,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_2_40 = AH_coherence_mat(yt_2_40,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  
  sqp10 = AH_coherence_mat(zt,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_2_20 = AH_coherence_mat(yt_2_20,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_2_30 = AH_coherence_mat(yt_2_30,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_2_40 = AH_coherence_mat(yt_2_40,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  
  sqp15 = AH_coherence_mat(zt,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_2_20 = AH_coherence_mat(yt_2_20,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_2_30 = AH_coherence_mat(yt_2_30,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_2_40 = AH_coherence_mat(yt_2_40,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  
  
  pg = oc(zt, spans = c(2, 3))
  pg_2_20 = oc(yt_2_20, spans = c(2, 3))
  pg_2_30 = oc(yt_2_30, spans = c(2, 3))
  pg_2_40 = oc(yt_2_40, spans = c(2, 3))
  
  
  qp = AH_coherence_mat2(zt,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_2_20 = AH_coherence_mat2(yt_2_20,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_2_30 = AH_coherence_mat2(yt_2_30,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_2_40 = AH_coherence_mat2(yt_2_40,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  
  
  msem[4,1] = msem[4,1]+rmse(sqp05_2_20,sqp05)
  msem[4,2] = msem[4,2]+rmse(sqp10_2_20,sqp10)
  msem[4,3] = msem[4,3]+rmse(sqp15_2_20,sqp15)
  msem[4,4] = msem[4,4]+rmse(qp_2_20,qp)
  msem[4,5] = msem[4,5]+rmse(pg_2_20,pg)
  
  msem[5,1] = msem[5,1]+rmse(sqp05_2_30,sqp05)
  msem[5,2] = msem[5,2]+rmse(sqp10_2_30,sqp10)
  msem[5,3] = msem[5,3]+rmse(sqp15_2_30,sqp15)
  msem[5,4] = msem[5,4]+rmse(qp_2_30,qp)
  msem[5,5] = msem[5,5]+rmse(pg_2_30,pg)
  
  msem[6,1] = msem[6,1]+rmse(sqp05_2_40,sqp05)
  msem[6,2] = msem[6,2]+rmse(sqp10_2_40,sqp10)
  msem[6,3] = msem[6,3]+rmse(sqp15_2_40,sqp15)
  msem[6,4] = msem[6,4]+rmse(qp_2_40,qp)
  msem[6,5] = msem[6,5]+rmse(pg_2_40,pg)
  
  yt_3_20 = yt
  yt_3_30 = yt
  yt_3_40 = yt
  for(j in 1:3){
    yt_3_20[,j] = type3(yt[,j], 10,5)
    yt_3_30[,j] = type3(yt[,j], 15,5)
    yt_3_40[,j] = type3(yt[,j], 20,5)}
  
  sqp05 = AH_coherence_mat(zt,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_3_20 = AH_coherence_mat(yt_3_20,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_3_30 = AH_coherence_mat(yt_3_30,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  sqp05_3_40 = AH_coherence_mat(yt_3_40,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
  
  sqp10 = AH_coherence_mat(zt,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_3_20 = AH_coherence_mat(yt_3_20,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_3_30 = AH_coherence_mat(yt_3_30,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  sqp10_3_40 = AH_coherence_mat(yt_3_40,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
  
  sqp15 = AH_coherence_mat(zt,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_3_20 = AH_coherence_mat(yt_3_20,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_3_30 = AH_coherence_mat(yt_3_30,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  sqp15_3_40 = AH_coherence_mat(yt_3_40,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
  
  
  pg = oc(zt, spans = c(2, 3))
  pg_3_20 = oc(yt_3_20, spans = c(2, 3))
  pg_3_30 = oc(yt_3_30, spans = c(2, 3))
  pg_3_40 = oc(yt_3_40, spans = c(2, 3))
  
  
  qp = AH_coherence_mat2(zt,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_3_20 = AH_coherence_mat2(yt_3_20,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_3_30 = AH_coherence_mat2(yt_3_30,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  qp_3_40 = AH_coherence_mat2(yt_3_40,freq,tau,psi=1e-6,bw = 0.05,reflect_order=2)
  
  
  msem[7,1] = msem[7,1]+rmse(sqp05_3_20,sqp05)
  msem[7,2] = msem[7,2]+rmse(sqp10_3_20,sqp10)
  msem[7,3] = msem[7,3]+rmse(sqp15_3_20,sqp15)
  msem[7,4] = msem[7,4]+rmse(qp_3_20,qp)
  msem[7,5] = msem[7,5]+rmse(pg_3_20,pg)
  
  msem[8,1] = msem[8,1]+rmse(sqp05_3_30,sqp05)
  msem[8,2] = msem[8,2]+rmse(sqp10_3_30,sqp10)
  msem[8,3] = msem[8,3]+rmse(sqp15_3_30,sqp15)
  msem[8,4] = msem[8,4]+rmse(qp_3_30,qp)
  msem[8,5] = msem[8,5]+rmse(pg_3_30,pg)
  
  msem[9,1] = msem[9,1]+rmse(sqp05_3_40,sqp05)
  msem[9,2] = msem[9,2]+rmse(sqp10_3_40,sqp10)
  msem[9,3] = msem[9,3]+rmse(sqp15_3_40,sqp15)
  msem[9,4] = msem[9,4]+rmse(qp_3_40,qp)
  msem[9,5] = msem[9,5]+rmse(pg_3_40,pg)
  
  
  asqp05 = asqp05 + sqp05/k
  asqp05_1_20 = asqp05_1_20 + sqp05_1_20/k
  asqp05_1_30 = asqp05_1_30 + sqp05_1_30/k
  asqp05_1_40 = asqp05_1_40 + sqp05_1_40/k
  
  asqp10 = asqp10 + sqp10/k
  asqp10_1_20 = asqp10_1_20 + sqp10_1_20/k
  asqp10_1_30 = asqp10_1_30 + sqp10_1_30/k
  asqp10_1_40 = asqp10_1_40 + sqp10_1_40/k
  
  asqp15 = asqp15 + sqp15/k
  asqp15_1_20 = asqp15_1_20 + sqp15_1_20/k
  asqp15_1_30 = asqp15_1_30 + sqp15_1_30/k
  asqp15_1_40 = asqp15_1_40 + sqp15_1_40/k
  
  apg = apg + pg/k
  apg_1_20 = apg_1_20 + pg_1_20/k
  apg_1_30 = apg_1_30 + pg_1_30/k
  apg_1_40 = apg_1_40 + pg_1_40/k
  
  aqp = aqp + qp/k
  aqp_1_20 = aqp_1_20 + qp_1_20/k
  aqp_1_30 = aqp_1_30 + qp_1_30/k
  aqp_1_40 = aqp_1_40 + qp_1_40/k
  
  asqp05_2_20 = asqp05_2_20 + sqp05_2_20/k
  asqp05_2_30 = asqp05_2_30 + sqp05_2_30/k
  asqp05_2_40 = asqp05_2_40 + sqp05_2_40/k
  
  asqp10_2_20 = asqp10_2_20 + sqp10_2_20/k
  asqp10_2_30 = asqp10_2_30 + sqp10_2_30/k
  asqp10_2_40 = asqp10_2_40 + sqp10_2_40/k
  
  asqp15_2_20 = asqp15_2_20 + sqp15_2_20/k
  asqp15_2_30 = asqp15_2_30 + sqp15_2_30/k
  asqp15_2_40 = asqp15_2_40 + sqp15_2_40/k
  
  apg_2_20 = apg_2_20 + pg_2_20/k
  apg_2_30 = apg_2_30 + pg_2_30/k
  apg_2_40 = apg_2_40 + pg_2_40/k
  
  aqp_2_20 = aqp_2_20 + qp_2_20/k
  aqp_2_30 = aqp_2_30 + qp_2_30/k
  aqp_2_40 = aqp_2_40 + qp_2_40/k
  
  asqp05_3_20 = asqp05_3_20 + sqp05_3_20/k
  asqp05_3_30 = asqp05_3_30 + sqp05_3_30/k
  asqp05_3_40 = asqp05_3_40 + sqp05_3_40/k
  
  asqp10_3_20 = asqp10_3_20 + sqp10_3_20/k
  asqp10_3_30 = asqp10_3_30 + sqp10_3_30/k
  asqp10_3_40 = asqp10_3_40 + sqp10_3_40/k
  
  asqp15_3_20 = asqp15_3_20 + sqp15_3_20/k
  asqp15_3_30 = asqp15_3_30 + sqp15_3_30/k
  asqp15_3_40 = asqp15_3_40 + sqp15_3_40/k
  
  apg_3_20 = apg_3_20 + pg_3_20/k
  apg_3_30 = apg_3_30 + pg_3_30/k
  apg_3_40 = apg_3_40 + pg_3_40/k
  
  aqp_3_20 = aqp_3_20 + qp_3_20/k
  aqp_3_30 = aqp_3_30 + qp_3_30/k
  aqp_3_40 = aqp_3_40 + qp_3_40/k
  
  print(i)
}

#####plot 
set.panel(3,5)
par(mar=c(3,3,2,1),mgp=c(2,0.5,0)) 

plot(freq,asqp05[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == hat(sigma)~'): Type 1'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[1] == 20 * hat(sigma) ),
                  expression( c[1] == 30 * hat(sigma) ),expression( c[1] == 40 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp05_1_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp05_1_30[1,2,,2],col='red',lty=2)
lines(freq,asqp05_1_40[1,2,,2],col='green',lty=2)

plot(freq,asqp10[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == 1.5*hat(sigma)~'): Type 1'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[1] == 20 * hat(sigma) ),
                  expression( c[1] == 30 * hat(sigma) ),expression( c[1] == 40 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp10_1_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp10_1_30[1,2,,2],col='red',lty=2)
lines(freq,asqp10_1_40[1,2,,2],col='green',lty=2)

plot(freq,asqp15[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == 2*hat(sigma)~'): Type 1'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[1] == 20 * hat(sigma) ),
                  expression( c[1] == 30 * hat(sigma) ),expression( c[1] == 40 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp15_1_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp15_1_30[1,2,,2],col='red',lty=2)
lines(freq,asqp15_1_40[1,2,,2],col='green',lty=2)

plot(freq,aqp[1,2,,2],type='l',ylim=c(0.01,0.45), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression("QC: Type 1"),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[1] == 20 * hat(sigma) ),
                  expression( c[1] == 30 * hat(sigma) ),expression( c[1] == 40 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,aqp_1_20[1,2,,2],col='blue',lty=2)
lines(freq,aqp_1_30[1,2,,2],col='red',lty=2)
lines(freq,aqp_1_40[1,2,,2],col='green',lty=2)

plot(((0:99)/200)[3:99],smooth.spline(apg[1,2,3:99],spar = 0.7)$y,type='l',ylim=c(0.3,1), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression("OC: Type 1"),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[1] == 20 * hat(sigma) ),
                  expression( c[1] == 30 * hat(sigma) ),expression( c[1] == 40 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(((0:99)/200)[3:99],smooth.spline(apg_1_20[1,2,3:99],spar = 0.7)$y,col='blue',lty=2)
lines(((0:99)/200)[3:99],smooth.spline(apg_1_30[1,2,3:99],spar = 0.7)$y,col='red',lty=2)
lines(((0:99)/200)[3:99],smooth.spline(apg_1_40[1,2,3:99],spar = 0.7)$y,col='green',lty=2)




plot(freq,asqp05[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == hat(sigma)~'): Type 2'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[2] == 10 * hat(sigma) ),
                  expression( c[2] == 15 * hat(sigma) ),expression( c[2] == 20 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp05_2_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp05_2_30[1,2,,2],col='red',lty=2)
lines(freq,asqp05_2_40[1,2,,2],col='green',lty=2)

plot(freq,asqp10[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == 1.5*hat(sigma)~'): Type 2'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[2] == 10 * hat(sigma) ),
                  expression( c[2] == 15 * hat(sigma) ),expression( c[2] == 20 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp10_2_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp10_2_30[1,2,,2],col='red',lty=2)
lines(freq,asqp10_2_40[1,2,,2],col='green',lty=2)

plot(freq,asqp15[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == 2*hat(sigma)~'): Type 2'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[2] == 10 * hat(sigma) ),
                  expression( c[2] == 15 * hat(sigma) ),expression( c[2] == 20 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp15_2_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp15_2_30[1,2,,2],col='red',lty=2)
lines(freq,asqp15_2_40[1,2,,2],col='green',lty=2)

plot(freq,aqp[1,2,,2],type='l',ylim=c(0.01,0.45), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression("QC: Type 2"),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[2] == 10 * hat(sigma) ),
                  expression( c[2] == 15 * hat(sigma) ),expression( c[2] == 20 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,aqp_2_20[1,2,,2],col='blue',lty=2)
lines(freq,aqp_2_30[1,2,,2],col='red',lty=2)
lines(freq,aqp_2_40[1,2,,2],col='green',lty=2)

plot(((0:99)/200)[3:99],smooth.spline(apg[1,2,3:99],spar = 0.7)$y,type='l',ylim=c(0.3,1), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression("OC: Type 2"),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend(x = 'top', 
       legend = c('No outlier',expression( c[2] == 10 * hat(sigma) ),
                  expression( c[2] == 15 * hat(sigma) ),expression( c[2] == 20 * hat(sigma) )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(((0:99)/200)[3:99],smooth.spline(apg_2_20[1,2,3:99],spar = 0.7)$y,col='blue',lty=2)
lines(((0:99)/200)[3:99],smooth.spline(apg_2_30[1,2,3:99],spar = 0.7)$y,col='red',lty=2)
lines(((0:99)/200)[3:99],smooth.spline(apg_2_40[1,2,3:99],spar = 0.7)$y,col='green',lty=2)


plot(freq,asqp05[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == hat(sigma)~'): Type 3'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend('top', 
       legend = c('No outlier',expression( c[3] == 10 ),
                  expression( c[3] == 15 ),expression( c[3] == 20 )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp05_3_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp05_3_30[1,2,,2],col='red',lty=2)
lines(freq,asqp05_3_40[1,2,,2],col='green',lty=2)

plot(freq,asqp10[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == 1.5*hat(sigma)~'): Type 3'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend('top', 
       legend = c('No outlier',expression( c[3] == 10 ),
                  expression( c[3] == 15 ),expression( c[3] == 20 )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp10_3_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp10_3_30[1,2,,2],col='red',lty=2)
lines(freq,asqp10_3_40[1,2,,2],col='green',lty=2)

plot(freq,asqp15[1,2,,2],type='l',ylim=c(0.1,0.55), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression('AHC ('~delta == 2*hat(sigma)~'): Type 3'),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend('top', 
       legend = c('No outlier',expression( c[3] == 10 ),
                  expression( c[3] == 15 ),expression( c[3] == 20 )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,asqp15_3_20[1,2,,2],col='blue',lty=2)
lines(freq,asqp15_3_30[1,2,,2],col='red',lty=2)
lines(freq,asqp15_3_40[1,2,,2],col='green',lty=2)

plot(freq,aqp[1,2,,2],type='l',ylim=c(0.01,0.45), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression("QC: Type 3"),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend('top', 
       legend = c('No outlier',expression( c[3] == 10 ),
                  expression( c[3] == 15 ),expression( c[3] == 20 )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(freq,aqp_3_20[1,2,,2],col='blue',lty=2)
lines(freq,aqp_3_30[1,2,,2],col='red',lty=2)
lines(freq,aqp_3_40[1,2,,2],col='green',lty=2)

plot(((0:99)/200)[3:99],smooth.spline(apg[1,2,3:99],spar = 0.7)$y,type='l',ylim=c(0.3,1), xlab='', ylab='',xaxt='n',yaxt='n')
axis(side = 1, tck = -0.02) ;axis(side = 2, tck = -0.02)
grid()
title(main = expression("OC: Type 3"),line=1)
title(xlab = expression(omega / (2*pi)), line = 2,cex.lab=1.2) 
legend('top', 
       legend = c('No outlier',expression( c[3] == 10 ),
                  expression( c[3] == 15 ),expression( c[3] == 20 )),
       lty = c(1,2,2,2),
       col = c( 'black','blue','red','green'),inset = 0.01,ncol=2,bty = "n")
lines(((0:99)/200)[3:99],smooth.spline(apg_3_20[1,2,3:99],spar = 0.7)$y,col='blue',lty=2)
lines(((0:99)/200)[3:99],smooth.spline(apg_3_30[1,2,3:99],spar = 0.7)$y,col='red',lty=2)
lines(((0:99)/200)[3:99],smooth.spline(apg_3_40[1,2,3:99],spar = 0.7)$y,col='green',lty=2)


######time

t0 = Sys.time()
for(i in 1:100){
  sqp05 = AH_coherence_mat(zt,freq,tau,psi=1*sd(zt),bw = 0.05,reflect_order=2)
}
tsqp05 =  Sys.time() - t0

t0 = Sys.time()
for(i in 1:100){
  sqp05 = AH_coherence_mat(zt,freq,tau,psi=1.5*sd(zt),bw = 0.05,reflect_order=2)
}
tsqp10 =  Sys.time() - t0

t0 = Sys.time()
for(i in 1:100){
  sqp05 = AH_coherence_mat(zt,freq,tau,psi=2*sd(zt),bw = 0.05,reflect_order=2)
}
tsqp15 =  Sys.time() - t0

t0 = Sys.time()
for(i in 1:100){
  sqp05 = AH_coherence_mat2(zt,freq,tau,psi=0.0001,bw = 0.05,reflect_order=2)
}
tqp =  Sys.time() - t0

t0 = Sys.time()
for(i in 1:100){
  sqp05 = oc(zt, spans = c(3, 5))
}
to =  Sys.time() - t0

tsqp05;tsqp10;tsqp15;tqp;to
