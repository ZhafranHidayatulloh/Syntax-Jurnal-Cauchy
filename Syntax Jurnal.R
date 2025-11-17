#Mempersiapkan Library yang dibutuhkan 
library(readxl)
library(MASS) 
library(psych) 
library(lmtest) 
library(ggplot2)
library(PLRModels)
library(writexl)

dataj=read_excel("")
n=nrow(dataj)

normalize_minmax <- function(x) {
  return ((x - min(x)) / (max(x) - min(x)))
}
# Normalisasi data
normalized_data <- normalize_minmax(dataj)
print(normalized_data)

X1<-normalized_data$X1
X2<-normalized_data$X2
Y1<-normalized_data$Y1
Y2<-normalized_data$Y2


#Uji Linieritas
library(lmtest)
MODEL1<-lm(Y1~X1, data=dataj) 
MODEL2<-lm(Y1~X2, data=dataj) 
MODEL3<-lm(Y2~X1, data=dataj)
MODEL4<-lm(Y2~X2, data=dataj)
MODEL5<-lm(Y2~Y1, data=dataj) 
resettest(MODEL1)
resettest(MODEL2)
resettest(MODEL3)
resettest(MODEL4)
resettest(MODEL5)


#----------------Membuat Fungsi Truncated Spline dan Kernel Uniform-------------
#Membuat fungsi truncated
truncated <- function(data, Knot) {
  result <- (data - Knot)
  result[data < Knot] <- 0
  return(result)
}

#Ramsey RESET Modif 1 Knot
RRT1K <- function(X, Y1) {
  n <- length(X)
  library(MASS)
  
  # Intersep
  X0 <- rep(1, n)
  
  # Model linier awal (tanpa knot)
  X01 <- cbind(X0, X)
  Bols1 <- ginv(t(X01) %*% X01) %*% (t(X01) %*% Y1)
  Y1top <- X01 %*% Bols1
  Err1 <- Y1 - Y1top
  
  # R-squared model awal (tanpa knot)
  R2_old <- 1 - (sum(Err1^2) - n * mean(Err1)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  
  # Menentukan vektor knot yang akan dicoba (Q1 ke Q3)
  KnotX <- sort(unique(X))
  if (length(KnotX) > 10) {
    KnotX <- KnotX[6:(length(KnotX)-5)]  # hapus 5 terendah dan 5 tertinggi
  }
  
  # Inisialisasi penyimpanan
  iter_knot <- matrix(0, nrow = length(KnotX), ncol = 4)
  colnames(iter_knot) <- c("prop", "knot", "GCV", "R2")
  
  # Inisialisasi nilai optimal
  GCVopt <- Inf
  k1opt <- KnotX[1]
  
  # Loop mencari knot optimal
  for (iter in 1:length(KnotX)) {
    k1 <- KnotX[iter]
    x2k1 <- truncated(X, k1)
    
    X02 <- cbind(X0, X, x2k1)
    Bols2 <- ginv(t(X02) %*% X02) %*% (t(X02) %*% Y1)
    Ftop2 <- X02 %*% Bols2
    Er2 <- Y1 - Ftop2
    
    GCV <- sqrt(sum(Er2^2) / n)
    R2 <- 1 - (sum(Er2^2) - n * mean(Er2)^2) / (sum(Y1^2) - n * mean(Y1)^2)
    
    iter_knot[iter, ] <- c((k1 - min(X)) / (max(X) - min(X)), k1, GCV, R2)
    
    if (GCV < GCVopt) {
      k1opt <- k1
      GCVopt <- GCV
    }
  }
  
  # Model terbaik dengan knot optimal
  x2k1 <- truncated(X, k1opt)
  X02 <- cbind(X0, X, x2k1)
  Bols2 <- ginv(t(X02) %*% X02) %*% (t(X02) %*% Y1)
  Ftop2 <- X02 %*% Bols2
  Er2 <- Y1 - Ftop2
  
  # Hitung R2 dan Fhit
  R2_new <- 1 - (sum(Er2^2) - n * mean(Er2)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  Fhit <- abs(R2_new - R2_old) * (n - 3) / ((1 - R2_new) * 1)
  Pvalue <- df(Fhit, 1, n - 3)
  
  # Output (bisa disesuaikan)
  return(list(Pvalue = Pvalue,
              R2_new = R2_new))
}

#Ramsey RESET Modif 2 Knot
RRT2K <- function(X, Y1) {
  n <- length(X)
  library(MASS)
  
  # Model awal tanpa spline
  X0 <- rep(1, n)
  X01 <- cbind(X0, X)
  Bols1 <- ginv(t(X01) %*% X01) %*% (t(X01) %*% Y1)
  Y1top <- X01 %*% Bols1
  Err1 <- Y1 - Y1top
  R2_old <- 1 - (sum(Err1^2) - n * mean(Err1)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  
  # Ambil knot dari data X antara Q1 dan Q3
  KnotX <- sort(unique(X))
  if (length(KnotX) > 10) {
    KnotX <- KnotX[6:(length(KnotX)-5)]  # hapus 5 terendah dan 5 tertinggi
  }
  nKnot <- length(KnotX)
  
  GCVopt <- Inf
  k1opt <- NA
  k2opt <- NA
  
  # Loop semua kombinasi dua knot (k1 < k2)
  for (i in 1:(nKnot - 1)) {
    for (j in (i + 1):nKnot) {
      k1 <- KnotX[i]
      k2 <- KnotX[j]
      
      x2k1 <- truncated(X, k1)
      x2k2 <- truncated(X, k2)
      
      # Skip jika hasil truncated tidak bervariasi atau identik
      if (all(x2k1 == 0) || all(x2k2 == 0) || var(x2k1) == 0 || var(x2k2) == 0) next
      
      X02 <- cbind(X0, X, x2k1, x2k2)
      if (qr(X02)$rank < ncol(X02)) next  # Hindari singular matrix
      
      Bols2 <- ginv(t(X02) %*% X02) %*% (t(X02) %*% Y1)
      Ftop2 <- X02 %*% Bols2
      Er2 <- Y1 - Ftop2
      GCV <- sqrt(sum(Er2^2) / n)
      
      if (GCV < GCVopt) {
        GCVopt <- GCV
        k1opt <- k1
        k2opt <- k2
      }
    }
  }
  
  # Final model dengan knot optimal
  x2k1 <- truncated(X, k1opt)
  x2k2 <- truncated(X, k2opt)
  X02 <- cbind(X0, X, x2k1, x2k2)
  Bols2 <- ginv(t(X02) %*% X02) %*% (t(X02) %*% Y1)
  Ftop2 <- X02 %*% Bols2
  Er2 <- Y1 - Ftop2
  
  R2_new <- 1 - (sum(Er2^2) - n * mean(Er2)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  
  # Uji F dan p-value dengan df = 2 untuk 2 spline
  Fhit <- abs(R2_new - R2_old) * (n - 4) / ((1 - R2_new) * 2)
  Pvalue <- df(Fhit, 2, n - 4)
  return(list(Pvalue = Pvalue,
              R2_new = R2_new))
}


#Ramsey Reset Modifikasi Fourier 1 Osilasi
RRF1O <- function(X, Y1) {
  n <- length(X)
  library(MASS)
  
  # Intersep
  X0 <- rep(1, n)
  
  # Model linier awal
  X01 <- cbind(X0, X)
  Bols1 <- ginv(t(X01) %*% X01) %*% (t(X01) %*% Y1)
  Y1top <- X01 %*% Bols1
  Err1 <- Y1 - Y1top
  # R-squared model awal (tanpa knot)
  R2_old <- 1 - (sum(Err1^2) - n * mean(Err1)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  
  #Model 1 Osialasi
  X02<-cbind(X0,X,cos(X))
  Bols2 <- ginv(t(X02) %*% X02) %*% (t(X02) %*% Y1)
  f2top <- X02 %*% Bols2
  Err2 <- Y1 - f2top
  R2_new <- 1 - (sum(Err2^2) - n * mean(Err2)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  Fhit <- abs(R2_new - R2_old) * (n - 3) / ((1 - R2_new) * 1)
  Pvalue <- df(Fhit, 1, n - 3)
  # Output
  return(list(Pvalue = Pvalue,
              R2_new = R2_new))
}

#Ramsey Reset Modifikasi Fourier 2 Osilasi
RRF2O <- function(X, Y1) {
  n <- length(X)
  library(MASS)
  
  # Intersep
  X0 <- rep(1, n)
  
  # Model linier awal
  X01 <- cbind(X0, X)
  Bols1 <- ginv(t(X01) %*% X01) %*% (t(X01) %*% Y1)
  Y1top <- X01 %*% Bols1
  Err1 <- Y1 - Y1top
  # R-squared model awal (tanpa knot)
  R2_old <- 1 - (sum(Err1^2) - n * mean(Err1)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  
  #Model 2 Osialasi
  X02<-cbind(X0,X,cos(X),cos(2*X))
  Bols2 <- ginv(t(X02) %*% X02) %*% (t(X02) %*% Y1)
  f2top <- X02 %*% Bols2
  Err2 <- Y1 - f2top
  R2_new <- 1 - sum(Err2^2) / sum((Y1 - mean(Y1))^2)
  Fhit <- abs(R2_new - R2_old) * (n - 4) / ((1 - R2_new) * 1)
  Pvalue <- df(Fhit, 2, n - 4)
  # Output
  return(list(Pvalue = Pvalue,
              R2_new = R2_new))
}

#Ramsey Reset Modifikasi Fourier 3 Osilasi
RRF3O <- function(X, Y1) {
  n <- length(X)
  library(MASS)
  
  # Intersep
  X0 <- rep(1, n)
  
  # Model linier awal
  X01 <- cbind(X0, X)
  Bols1 <- ginv(t(X01) %*% X01) %*% (t(X01) %*% Y1)
  Y1top <- X01 %*% Bols1
  Err1 <- Y1 - Y1top
  # R-squared model awal (tanpa knot)
  R2_old <- 1 - (sum(Err1^2) - n * mean(Err1)^2) / (sum(Y1^2) - n * mean(Y1)^2)
  
  #Model 3 Osialasi
  X02<-cbind(X0,X,cos(X),cos(2*X),cos(3*X))
  Bols2 <- ginv(t(X02) %*% X02) %*% (t(X02) %*% Y1)
  f2top <- X02 %*% Bols2
  Err2 <- Y1 - f2top
  R2_new <- 1 - sum(Err2^2) / sum((Y1 - mean(Y1))^2)
  Fhit <- abs(R2_new - R2_old) * (n - 5) / ((1 - R2_new) * 1)
  Pvalue <- df(Fhit, 3, n - 5)
  # Output
  return(list(Pvalue = Pvalue,
              R2_new = R2_new))
}

#X1-Y1
RRT1K(X1,Y1)
RRT2K(X1,Y1)
RRF1O(X1,Y1)
RRF2O(X1,Y1)
RRF3O(X1,Y1)
summary(MODEL1)

#X2-Y1
RRT1K(X2,Y1)
RRT2K(X2,Y1)
RRF1O(X2,Y1)
RRF2O(X2,Y1)
RRF3O(X2,Y1)

#X1-Y2
RRT1K(X1,Y2)
RRT2K(X1,Y2)
RRF1O(X1,Y2)
RRF2O(X1,Y2)
RRF3O(X1,Y2)

#X2-Y2
RRT1K(X2,Y2)
RRT2K(X2,Y2)
RRF1O(X2,Y2)
RRF2O(X2,Y2)
RRF3O(X2,Y2)

#Y1-Y2
RRT1K(Y1,Y2)
RRT2K(Y1,Y2)
RRF1O(Y1,Y2)
RRF2O(Y1,Y2)
RRF3O(Y1,Y2)


#----------------------------------------------------------
#  SIMULASI EFEKTIVITAS MODIFIED RAMSEY RESET vs RESET BIASA
#----------------------------------------------------------

set.seed(123)   # supaya hasil bisa direplikasi

# ------------------ 1. DATA GENERATING PROCESS (DGP) ------------------
# Semua X ~ Uniform(0,1), lalu Y dibentuk nonlinier sesuai pola simulasi

# Truncated 1 Knot (misal knot sebenarnya di 0.5)
DGP_trunc1 <- function(n) {
  X  <- runif(n, 0, 1)
  e  <- rnorm(n, 0, 0.3)
  k1 <- 0.5
  Y  <- 1 + 2*X + 2*truncated(X, k1) + e
  data.frame(X = X, Y = Y)
}

# Truncated 2 Knot (misal knot di 0.3 dan 0.7)
DGP_trunc2 <- function(n) {
  X  <- runif(n, 0, 1)
  e  <- rnorm(n, 0, 0.3)
  k1 <- 0.3
  k2 <- 0.7
  Y  <- 1 + 2*X + 2*truncated(X, k1) - 1.5*truncated(X, k2) + e
  data.frame(X = X, Y = Y)
}

# Fourier 1 Osilasi
DGP_fourier1 <- function(n) {
  X  <- runif(n, 0, 1)
  e  <- rnorm(n, 0, 0.3)
  Y  <- 1 + 2*X + cos(X) + e
  data.frame(X = X, Y = Y)
}

# Fourier 2 Osilasi
DGP_fourier2 <- function(n) {
  X  <- runif(n, 0, 1)
  e  <- rnorm(n, 0, 0.3)
  Y  <- 1 + 2*X + cos(X) + 0.8*cos(2*X) + e
  data.frame(X = X, Y = Y)
}

# Fourier 3 Osilasi
DGP_fourier3 <- function(n) {
  X  <- runif(n, 0, 1)
  e  <- rnorm(n, 0, 0.3)
  Y  <- 1 + 2*X + cos(X) + 0.8*cos(2*X) + 0.6*cos(3*X) + e
  data.frame(X = X, Y = Y)
}

# ------------------ 2. FUNGSI UMUM SIMULASI ------------------

# Fungsi ini menghitung p_base, p_mod, SE, dan ER
simulate_ER <- function(DGP_fun, test_mod_fun,
                        n = 100, R = 1000, alpha = 0.05) {
  # vektor indikator "identifikasi benar" (reject H0 linear)
  correct_base <- logical(R)
  correct_mod  <- logical(R)
  
  for (r in 1:R) {
    dat <- DGP_fun(n)
    X   <- dat$X
    Y   <- dat$Y
    
    # --- baseline: standard Ramsey RESET ---
    mod_lin  <- lm(Y ~ X)
    p_base_r <- resettest(mod_lin)$p.value
    correct_base[r] <- (p_base_r < alpha)
    
    # --- modified RESET ---
    test_mod <- test_mod_fun(X, Y)
    p_mod_r  <- test_mod$Pvalue
    correct_mod[r] <- (p_mod_r < alpha)
  }
  
  # proporsi keberhasilan
  p_base <- mean(correct_base)
  p_mod  <- mean(correct_mod)
  
  # Monte Carlo standard error
  se_base <- sqrt(p_base*(1 - p_base)/R)
  se_mod  <- sqrt(p_mod *(1 - p_mod )/R)
  
  ER <- p_mod / p_base
  
  return(list(
    p_mod   = p_mod,
    se_mod  = se_mod,
    p_base  = p_base,
    se_base = se_base,
    ER      = ER
  ))
}

# ------------------ 3. MENJALANKAN SIMULASI ------------------

R  <- 1000    # jumlah replikasi
nN <- 100     # ukuran sampel tiap replikasi

# Truncated 1 Knot
sim_T1 <- simulate_ER(DGP_trunc1,  RRT1K, n = nN, R = R)

# Truncated 2 Knot
sim_T2 <- simulate_ER(DGP_trunc2,  RRT2K, n = nN, R = R)

# Fourier 1 Osilasi
sim_F1 <- simulate_ER(DGP_fourier1, RRF1O, n = nN, R = R)

# Fourier 2 Osilasi
sim_F2 <- simulate_ER(DGP_fourier2, RRF2O, n = nN, R = R)

# Fourier 3 Osilasi
sim_F3 <- simulate_ER(DGP_fourier3, RRF3O, n = nN, R = R)

# ------------------ 4. MERANGKUM DALAM TABEL ------------------

hasil_simulasi <- data.frame(
  Pattern = c("Truncated 1 Knot",
              "Truncated 2 Knot",
              "Fourier 1 Osilasi",
              "Fourier 2 Osilasi",
              "Fourier 3 Osilasi"),
  P_mod       = c(sim_T1$p_mod,  sim_T2$p_mod,  sim_F1$p_mod,  sim_F2$p_mod,  sim_F3$p_mod),
  MC_SE_mod   = c(sim_T1$se_mod, sim_T2$se_mod, sim_F1$se_mod, sim_F2$se_mod, sim_F3$se_mod),
  P_base      = c(sim_T1$p_base, sim_T2$p_base, sim_F1$p_base, sim_F2$p_base, sim_F3$p_base),
  MC_SE_base  = c(sim_T1$se_base,sim_T2$se_base,sim_F1$se_base,sim_F2$se_base,sim_F3$se_base),
  ER          = c(sim_T1$ER,     sim_T2$ER,     sim_F1$ER,     sim_F2$ER,     sim_F3$ER)
)

print(hasil_simulasi)


#=================Pemilihan Titik Knot Optimal===================
#Pemilihan titik knot (1 knot)
cari_knot_1 <- function(X, Y) {
  n  <- length(X)
  X0 <- rep(1, n)
  
  # kandidat knot dari data
  KnotX <- sort(unique(X))
  if (length(KnotX) > 10) {
    KnotX <- KnotX[6:(length(KnotX) - 5)]
  }
  
  GCVopt <- Inf
  k1opt  <- NA
  
  for (k1 in KnotX) {
    xk <- truncated(X, k1)
    
    # truncated tidak boleh nol semua
    if (all(xk == 0) || var(xk) == 0) next
    
    Xs  <- cbind(X0, X, xk)
    if (qr(Xs)$rank < ncol(Xs)) next
    
    Bols <- MASS::ginv(t(Xs) %*% Xs) %*% (t(Xs) %*% Y)
    Yhat <- Xs %*% Bols
    Err  <- Y - Yhat
    
    GCV <- sum(Err^2) / n
    
    if (GCV < GCVopt) {
      GCVopt <- GCV
      k1opt  <- k1
    }
  }
  
  list(
    knot_opt = k1opt,
    prop     = (k1opt - min(X)) / (max(X) - min(X)),
    GCV      = GCVopt
  )
}


#Pemilihan titik knot (2 knot)
cari_knot_2 <- function(X, Y) {
  n  <- length(X)
  X0 <- rep(1, n)
  
  # kandidat knot
  KnotX <- sort(unique(X))
  if (length(KnotX) > 10) {
    KnotX <- KnotX[6:(length(KnotX) - 5)]
  }
  
  nKnot <- length(KnotX)
  
  GCVopt <- Inf
  k1opt  <- NA
  k2opt  <- NA
  
  for (i in 1:(nKnot - 1)) {
    for (j in (i + 1):nKnot) {
      k1 <- KnotX[i]
      k2 <- KnotX[j]
      
      xk1 <- truncated(X, k1)
      xk2 <- truncated(X, k2)
      
      # pasti gak boleh nol / tidak bervariasi
      if (all(xk1 == 0) || all(xk2 == 0)) next
      if (var(xk1) == 0 || var(xk2) == 0) next
      
      Xs <- cbind(X0, X, xk1, xk2)
      if (qr(Xs)$rank < ncol(Xs)) next
      
      Bols <- MASS::ginv(t(Xs) %*% Xs) %*% (t(Xs) %*% Y)
      Yhat <- Xs %*% Bols
      Err  <- Y - Yhat
      
      GCV <- sum(Err^2) / n
      
      if (GCV < GCVopt) {
        GCVopt <- GCV
        k1opt  <- k1
        k2opt  <- k2
      }
    }
  }
  
  list(
    knot1_opt = k1opt,
    knot2_opt = k2opt,
    prop1     = (k1opt - min(X)) / (max(X) - min(X)),
    prop2     = (k2opt - min(X)) / (max(X) - min(X)),
    GCV       = GCVopt
  )
}

# X1 -> Y1 (2 knot optimal)
opt_X1_Y1 <- cari_knot_2(X1, Y1)

# X1 -> Y2 (2 knot optimal)
opt_X1_Y2 <- cari_knot_2(X1, Y2)

# Y1 -> Y2 (1 knot optimal)
opt_Y1_Y2 <- cari_knot_1(Y1, Y2)

opt_X1_Y1
opt_X1_Y2
opt_Y1_Y2

k11<-opt_X1_Y1$knot1_opt
k12<-opt_X1_Y1$knot2_opt

k21<-opt_X1_Y2$knot1_opt
k22<-opt_X1_Y2$knot2_opt

k31<-opt_Y1_Y2$knot_opt



#Bobot
X0<-rep(1,n)
X01 <- cbind(X0, X1, X2)
X02 <- cbind(X0, X1, X2, Y1)  
B1<-solve(t(X01) %*% X01) %*% (t(X01) %*% Y1)
B2<-solve(t(X02) %*% X02) %*% (t(X02) %*% Y2)
E1 <- Y1 - X01 %*% B1
E2 <- Y2 - X02 %*% B2
Sigma1 <- sqrt(sum((E1)^2))
Sigma2 <- sqrt(sum((E2)^2))
Sigma12 <- cor(Y1,Y2)*sqrt(Sigma1*Sigma2)
I_n <- diag(n)

S11 <- Sigma1 * I_n
S22 <- Sigma2 * I_n
S12 <- Sigma12 * I_n

Sigma <- rbind(
  cbind(S11, S12),
  cbind(S12, S22)
)
W <- ginv(Sigma)
W<-as.matrix(W)

#=======================================================
#===================Estimasi Parameter==================
#=======================================================
x0<-rep(1,n)
xy1<-cbind(x0,X1,truncated(X1,k11), truncated(X1,k12), X2, cos(X2))
xy2<-cbind(x0,X1,truncated(X1,k21), truncated(X1,k22), X2, cos(X2), Y1, truncated(Y1,k31))
xx1 <- rbind(xy1, matrix(0, n, ncol(xy1)))   # atas isi (Y1), bawah nol
xx2 <- rbind(matrix(0, n, ncol(xy2)), xy2)   # atas nol, bawah isi (Y2)
xx  <- cbind(xx1, xx2)
xx<-as.matrix(xx)
y <- as.matrix(c(Y1, Y2))

Btruncwls<-ginv(t(xx)%*%W%*%xx)%*%(t(xx)%*%W%*%y)
ftopi<-xx%*%Btruncwls
Error<-y-ftopi
GCVBest<-sqrt(sum(Error^2) / n)
y1topi<-rep(0:0,each=n)
y2topi<-rep(0:0,each=n)
error1<-rep(0:0,each=n)
error2<-rep(0:0,each=n)
for (i in 1:n) {
  y1topi[i]=ftopi[i]
  y2topi[i]=ftopi[i+n]
  error1[i]=Error[i]
  error2[i]=Error[i+n]
}
R21=1-(sum(error1^2)-n*mean(error1)^2)/ (sum(Y1^2)-n*mean(Y1)^2)
R22=1-(sum(error2^2)-n*mean(error2)^2)/ (sum(Y2^2)-n*mean(Y2)^2)
R2=1-(1-R21)*(1-R22)


#=======================================================
#============== 5-Fold Cross Validation  ===============
#=======================================================
set.seed(123)          # supaya hasil bisa diulang
K          <- 5        # jumlah split
prop_train <- 0.7      # 70% training

cv_results <- data.frame(
  Fold        = 1:K,
  AdjR2_total = NA,
  GCV_model   = NA
)

for (k in 1:K) {
  #------------------ Bagi data 70:30 ------------------
  n_train <- floor(prop_train * n)
  train_idx <- sample(1:n, size = n_train, replace = FALSE)
  test_idx  <- setdiff(1:n, train_idx)
  
  # Data train
  X1_tr <- X1[train_idx]
  X2_tr <- X2[train_idx]
  Y1_tr <- Y1[train_idx]
  Y2_tr <- Y2[train_idx]
  n_tr  <- length(train_idx)
  
  # Data test
  X1_te <- X1[test_idx]
  X2_te <- X2[test_idx]
  Y1_te <- Y1[test_idx]
  Y2_te <- Y2[test_idx]
  n_te  <- length(test_idx)
  
  #================ Bobot W pakai data TRAIN ================
  x0_tr  <- rep(1, n_tr)
  X01_tr <- cbind(x0_tr, X1_tr, X2_tr)
  X02_tr <- cbind(x0_tr, X1_tr, X2_tr, Y1_tr)
  
  B1_tr <- solve(t(X01_tr) %*% X01_tr) %*% (t(X01_tr) %*% Y1_tr)
  B2_tr <- solve(t(X02_tr) %*% X02_tr) %*% (t(X02_tr) %*% Y2_tr)
  
  E1_tr <- Y1_tr - X01_tr %*% B1_tr
  E2_tr <- Y2_tr - X02_tr %*% B2_tr
  
  Sigma1_tr  <- sqrt(sum(E1_tr^2))
  Sigma2_tr  <- sqrt(sum(E2_tr^2))
  Sigma12_tr <- cor(Y1_tr, Y2_tr) * sqrt(Sigma1_tr * Sigma2_tr)
  
  I_tr   <- diag(n_tr)
  S11_tr <- Sigma1_tr  * I_tr
  S22_tr <- Sigma2_tr  * I_tr
  S12_tr <- Sigma12_tr * I_tr
  
  Sigma_tr <- rbind(
    cbind(S11_tr, S12_tr),
    cbind(S12_tr, S22_tr)
  )
  W_tr <- MASS::ginv(Sigma_tr)
  W_tr <- as.matrix(W_tr)
  
  #============= Estimasi parameter di data TRAIN ============
  xy1_tr <- cbind(
    x0_tr,
    X1_tr,
    truncated(X1_tr, k11), truncated(X1_tr, k12),
    X2_tr, cos(X2_tr)
  )
  
  xy2_tr <- cbind(
    x0_tr,
    X1_tr,
    truncated(X1_tr, k21), truncated(X1_tr, k22),
    X2_tr, cos(X2_tr),
    Y1_tr, truncated(Y1_tr, k31)
  )
  
  xx1_tr <- rbind(xy1_tr, matrix(0, n_tr, ncol(xy1_tr)))
  xx2_tr <- rbind(matrix(0, n_tr, ncol(xy2_tr)), xy2_tr)
  xx_tr  <- cbind(xx1_tr, xx2_tr)
  y_tr   <- as.matrix(c(Y1_tr, Y2_tr))
  
  B_trunc_tr <- MASS::ginv(t(xx_tr) %*% W_tr %*% xx_tr) %*% (t(xx_tr) %*% W_tr %*% y_tr)
  
  #============= Prediksi & error di data TEST ===============
  x0_te <- rep(1, n_te)
  
  xy1_te <- cbind(
    x0_te,
    X1_te,
    truncated(X1_te, k11), truncated(X1_te, k12),
    X2_te, cos(X2_te)
  )
  
  xy2_te <- cbind(
    x0_te,
    X1_te,
    truncated(X1_te, k21), truncated(X1_te, k22),
    X2_te, cos(X2_te),
    Y1_te, truncated(Y1_te, k31)
  )
  
  xx1_te <- rbind(xy1_te, matrix(0, n_te, ncol(xy1_te)))
  xx2_te <- rbind(matrix(0, n_te, ncol(xy2_te)), xy2_te)
  xx_te  <- cbind(xx1_te, xx2_te)
  y_te   <- as.matrix(c(Y1_te, Y2_te))
  
  fhat_te <- xx_te %*% B_trunc_tr
  err_te  <- y_te - fhat_te
  
  # GCV untuk split ke-k
  GCV_k <- sqrt(sum(err_te^2) / n_te)
  
  # Pisah error Y1 & Y2
  err1_te <- err_te[1:n_te]
  err2_te <- err_te[(n_te + 1):(2 * n_te)]
  
  R21_k <- 1 - (sum(err1_te^2) - n_te * mean(err1_te)^2) /
    (sum(Y1_te^2) - n_te * mean(Y1_te)^2)
  
  R22_k <- 1 - (sum(err2_te^2) - n_te * mean(err2_te)^2) /
    (sum(Y2_te^2) - n_te * mean(Y2_te)^2)
  
  R2tot_k <- 1 - (1 - R21_k) * (1 - R22_k)
  
  cv_results$AdjR2_total[k] <- R2tot_k
  cv_results$GCV_model[k]   <- GCV_k
}

# Tambah baris rata-rata (Mean) seperti di tabel
cv_summary <- rbind(
  cv_results,
  data.frame(
    Fold        = "Mean",
    AdjR2_total = mean(cv_results$AdjR2_total),
    GCV_model   = mean(cv_results$GCV_model)
  )
)

cv_summary


#=============================================
#==========Resampling Jackknife===============
#=============================================
data0<-cbind(X1,X2,Y1,Y2)
data0=as.matrix(data0)
nres=n-1
id_asli=matrix(c(rep(0,n)),n,1)
for (i in 1:n){
  id_asli[i]=i
}
datasekun=cbind(data0,id_asli)
x00=rep(1:1,each=nres)

set.seed(1)
ch=rnorm(n,0,1)
idresampling1=id_asli[order(ch)]
idresampling=matrix(c(rep(0,nres)),nres,1)
for (i in 1:nres){
  idresampling[i]=idresampling1[i]
}
data1=matrix(c(rep(0,nres*4)),nres,4)
for (i in 1:nres){
  for (j in 1:4)
  {
    data1[i,j]=data0[idresampling[i],j]
  }
}
dataresampling1 <- cbind(data1, idresampling)
#sampel resampling pertama, sbg contoh n=130
dataresampling1

B=1000
bkoef=length(Btruncwls)
coef.reg=matrix(c(rep(0,bkoef*B)),B,bkoef)

for (k in 1:B){
  #resampling resampling
  set.seed(k)
  ch=rnorm(n,0,1)
  idresampling1=id_asli[order(ch)]
  idresampling=matrix(c(rep(0,nres)),nres,1)
  for (jj in 1:nres){
    idresampling[jj]=idresampling1[jj]
  }
  data1=matrix(c(rep(0,nres*4)),nres,4)
  for (i in 1:nres){
    for (j in 1:4)
    {
      data1[i,j]=data0[idresampling[i],j]
    }}
  
  x1=matrix(c(rep(0,nres)),nres,1)
  x2=matrix(c(rep(0,nres)),nres,1)
  y1=matrix(c(rep(0,nres)),nres,1)
  y2=matrix(c(rep(0,nres)),nres,1)
  for (i in 1:nres)
  {
    x1[i]=data1[i,1]
    x2[i]=data1[i,2]
    y1[i]=data1[i,3]
    y2[i]=data1[i,4]
  }
  
  #Bobot
  x0<-rep(1,nres)
  X01 <- cbind(x0, x1, x2)
  X02 <- cbind(x0, x1, x2, y1)  
  B1<-solve(t(X01) %*% X01) %*% (t(X01) %*% y1)
  B2<-solve(t(X02) %*% X02) %*% (t(X02) %*% y2)
  E1 <- y1 - X01 %*% B1
  E2 <- y2 - X02 %*% B2
  Sigma1 <- sqrt(sum((E1)^2))
  Sigma2 <- sqrt(sum((E2)^2))
  Sigma12 <- cor(Y1,Y2)*sqrt(Sigma1*Sigma2)
  I_nres <- diag(nres)
  
  S11 <- Sigma1 * I_nres
  S22 <- Sigma2 * I_nres
  S12 <- Sigma12 * I_nres
  
  Sigma <- rbind(
    cbind(S11, S12),
    cbind(S12, S22)
  )
  W <- ginv(Sigma)
  W<-as.matrix(W)
  
  xy1<-cbind(x0,x1,truncated(x1,k11), truncated(x1,k12), x2, cos(x2))
  xy2<-cbind(x0,x1,truncated(x1,k21), truncated(x1,k22), x2, cos(x2), y1, truncated(y1,k31))
  xx1 <- rbind(xy1, matrix(0, nres, ncol(xy1)))   # atas isi (Y1), bawah nol
  xx2 <- rbind(matrix(0, nres, ncol(xy2)), xy2)   # atas nol, bawah isi (Y2)
  xx  <- cbind(xx1, xx2)
  xx<-as.matrix(xx)
  y <- as.matrix(c(y1, y2))
  Btruncwls<-ginv(t(xx)%*%W%*%xx)%*%(t(xx)%*%W%*%y)
  
  coef.reg[k,1]=Btruncwls[1]
  coef.reg[k,2]=Btruncwls[2]
  coef.reg[k,3]=Btruncwls[3]
  coef.reg[k,4]=Btruncwls[4]
  coef.reg[k,5]=Btruncwls[5]
  coef.reg[k,6]=Btruncwls[6]
  coef.reg[k,7]=Btruncwls[7]
  coef.reg[k,8]=Btruncwls[8]
  coef.reg[k,9]=Btruncwls[9]
  coef.reg[k,10]=Btruncwls[10]
  coef.reg[k,11]=Btruncwls[11]
  coef.reg[k,12]=Btruncwls[12]
  coef.reg[k,13]=Btruncwls[13]
  coef.reg[k,14]=Btruncwls[14]
}

# Membuat 14 matriks nol berukuran Bx1
for (j in 1:14) {
  assign(paste0("P0", j), matrix(0, B, 1))
}

# Mengisi nilai dari coef.reg ke masing-masing matriks
for (j in 1:14) {
  assign(paste0("P0", j), coef.reg[, j])
}

#Pengaruh full
for (j in 1:14) {
  Pj <- get(paste0("P0", j))        # mengambil variabel P01, P02, dst
  assign(paste0("P0", j, ".mean"), mean(Pj))
  assign(paste0("P0", j, ".se"), sd(Pj))
}

#Pengaruh Langsung X1->Y1
PR11.mean<-mean(P02)
PR11.se<-sd(P02)

PR21.mean<-mean(P02+P03)
PR21.se<-sd(P03+P05)

PR31.mean<-mean(P02+P03+P04)
PR31.se<-sd(P02+P03+P04)

#Pengaruh Langsung X1->Y2
PR12.mean<-mean(P08)
PR12.se<-sd(P08)

PR22.mean<-mean(P08+P09)
PR22.se<-sd(P08+P09)

PR32.mean<-mean(P08+P09+P010)
PR32.se<-sd(P08+P09+P010)

#Pengaruh Langsung Y1->Y2
PR13.mean<-mean(P013)
PR13.se<-sd(P013)

PR23.mean<-mean(P013+P014)
PR23.se<-sd(P013+P014)

Coef_Res<-c(P01.mean,PR11.mean, PR12.mean,PR13.mean, P05.mean, P06.mean, P07.mean, PR12.mean, 
            PR22.mean, PR32.mean,P011.mean, P012.mean, PR13.mean, PR23.mean)

SE_Res<-c(P01.se,PR11.se, PR12.se,PR13.se, P05.se, P06.se, P07.se, PR12.se, PR22.se, PR32.se,
          P011.se, P012.se, PR13.se, PR23.se)


CR_Res<-Coef_Res/SE_Res

P.Val_Res= dt(CR_Res,n-1)



Sig_Res=rep(0:0,each=4)
for (i in 1:14){
  if (P.Val_Res[i]<=0.05)
  {
    Sig_Res[i]=1
  }
}

z <- 1.96

CI_Lower <- Coef_Res - z * SE_Res
CI_Upper <- Coef_Res + z * SE_Res
CI_All <- cbind(CI_Lower, CI_Upper)
colnames(CI_All) <- c("CI_95_Lower", "CI_95_Upper")

Output.Resampling=cbind(P.Val_Res,CI_All,Sig_Res)
Output.Resampling
