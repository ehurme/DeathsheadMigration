library(tidyverse)
library(move2)
library(terra)
library(units)
library(mclust)

load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")

# --- data ---
tolerance <- 6
x <- log10(abs(md$d_displacement[md$dt_prev > (24-tolerance)*3600 &
                                 md$dt_prev < (24+tolerance) *3600]))
x <- x[which(x > 0)]

# --- select model via BIC (keep your logic, but make it robust) ---
BIC <- mclust::mclustBIC(x)
plot(BIC)

bestmodel <- names(summary(BIC)[1])
disp_modelnames <- substr(bestmodel,1,1)
disp_clusters <- substr(bestmodel,3,3) |> as.numeric()

# --- fit mixture ---
fit_disp <- densityMclust(x, plot = FALSE, G = disp_clusters, modelNames = disp_modelnames)

# --- cluster membership (hard) + sizes ---
z_hard <- max.col(fit_disp$z)              # 1..G
tab <- table(z_hard)

if (length(tab) < 2) stop("Need at least 2 clusters to define 'second-largest' cluster.")

second_cluster <- as.integer(names(tab)[length(tab)-1])

# --- extract component parameters (1D) ---
mu    <- as.numeric(fit_disp$parameters$mean)

# variance structure differs by model; for 1D, mclust stores a 'variance$sigmasq' vector (often length G)
sig2  <- as.numeric(fit_disp$parameters$variance$sigmasq)
sd_g  <- sqrt(sig2)

thr <- mu[second_cluster] + sd_g[second_cluster]

# --- prepare densities for plotting: per-component + mixture ---
w <- as.numeric(fit_disp$parameters$pro)   # mixing proportions

grid <- seq(min(x), max(x), length.out = 2000)
dens_comp <- sapply(seq_len(length(mu)), function(k) w[k] * dnorm(grid, mean = mu[k], sd = sd_g[k]))
dens_mix  <- rowSums(dens_comp)

# --- plot (base R): histogram + component Gaussians + mixture + threshold ---
hist(x, breaks = 50, freq = FALSE, col = "grey85", border = "white",
     main = "",
     xlab = "log10(Daily Displacement (km))")

lines(grid, dens_mix, lwd = 2)  # mixture density

for (k in seq_len(ncol(dens_comp))) {
  lines(grid, dens_comp[,k], lwd = 2, lty = 2, col = k+1)
}

abline(v = thr, lwd = 2, lty = 3, col = 4)
abline(v = log10(30))

legend("topright",
       legend = c("Mixture", paste0("Component ", seq_len(ncol(dens_comp))),
                  paste0("Threshold (μ₂ + 1σ) = ", round(thr, 3))),
       lty = c(1, rep(2, ncol(dens_comp)), 3),
       lwd = 2, bty = "n", col = c(1:4))

# --- print threshold info ---
cat("Second-largest cluster =", second_cluster, "\n",
    "mu =", mu[second_cluster], "\n",
    "sd =", sd_g[second_cluster], "\n",
    "threshold =", thr, "\n")

displacement_d_threshold <- 10^thr # 59 km
displacement_d_threshold <- 20
save(displacement_d_threshold, file = "../../../Dropbox/MPI/Leisleri/Data/rdata/displacement_d_threshold.robj")

md$migration_night <- ifelse(abs(md$d_displacement) > displacement_d_threshold, 1, 0)
md$year <- year(md$timestamp)
md$season <- ifelse(month(md$timestamp) > 7, "fall", "spring")

md %>% filter(dt_prev > (24-tolerance)*3600, dt_prev < (24+tolerance)*3600, migration_night == 1) %>%
  group_by(year, season) %>%
  reframe(n = n())

# should we use distance or displacement? for some reason, distance is almost always greater than displacement
