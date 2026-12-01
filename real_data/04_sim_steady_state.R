# Simulate steady-state ice sheet/ice shelf profile along a flowline

setwd("~/SSA_model/CNN/real_data/")

library(qs)
library(dplyr)
library(fields)
library(Matrix)
library(matrixStats)
library(R.utils)
library(mvtnorm)
library(ggplot2)
library(mgcv)
library(FRK)
# library("qlcMatrix")
# library("fastmatrix")
# library("expm")
# library("sp")
# library(sf)

source("./source/create_params.R")
# source("./source/simulate_friction.R")
source("./source/solve_ssa_nl_relax.R")
source("./source/solve_velocity_azm.R")
source("./source/solve_thickness.R")
source("./source/surface_elev.R")
source("./source/simulate_friction.R")
source("./source/fit_basis.R")

rerun_steady_state <- T
use_basal_melt_data <- F
use_prior_mean <- F
use_relaxation <- F

data_dir <- "./data/"
data_date <- "20241111" #"20241103"

## Physical params
params <- list(
  secpera = 31556926, # seconds per annum
  n = 3.0, # exponent in Glen's flow law
  rho_i = 917.0, # ice density
  rho_w = 1028.0, # sea water density
  g = 9.81 # gravity constant
  # A = 4.227e-25, #1.4579e-25, # flow rate parameter
)

params$m <- 1 / params$n
params$B <- 0.55 * 1e6 * params$secpera^params$m
params$A <- params$B^(-params$n)

## Flowline data
# flowline <- readRDS(paste0(data_dir, "/flowline_regrid.rds"))
flowline <- qread(paste0(data_dir, "/flowline_regrid.qs"))
J <- nrow(flowline) # number of grid points
# flowline <- flowline[1:J, ]
flowline_dist <- sqrt((flowline$x[2:J] - flowline$x[1:(J-1)])^2 + (flowline$y[2:J] - flowline$y[1:(J-1)])^2)
flowline_dist <- c(0, cumsum(na.omit(flowline_dist)))

## Simulate bed

bed_prior <- qread(file = paste0("./data/bedmap/GP_fit_exp.qs"))
L <- t(chol(bed_prior$cov))

if (use_prior_mean) {
    bed_sim <- bed_prior$mean
} else {
    bed_sim <- bed_prior$mean + L %*% rnorm(nrow(L))
}

## Fit basis to bed
n_bed_basis <- 150
bed_basis <- fit_bed_basis(
        nbasis = n_bed_basis, domain = flowline_dist,
        bed_arr = t(bed_sim - bed_prior$mean), # centre the bed around the prior mean
        lengthscale = 2.5e3,
        parallelise = F
    )
bed_sim <- t(bed_basis$fitted_values) + bed_prior$mean

# qsave(bed_sim, file = paste0(data_dir, "training_data/bed_sim_steady_state.qs"))

## Bedmachine data to compare
bedmachine_data <- qread(paste0("./data/bedmachine/flowline_bedmachine.qs"))
bedmachine <- bedmachine_data$bed_avg

## BedMap observations 
bed_obs_df <- qread(file = paste0("./data/bedmap/bed_obs_df_all.qs"))

## Plot bed profile
bed_df <- data.frame(
    dist = flowline_dist/1000,
    bed_sim = bed_sim,
    bed_basis = t(bed_basis$fitted_values) + bed_prior$mean,
    bedmachine = bedmachine
)

bed_plot <- ggplot() +
    geom_line(data = bed_df, aes(x = dist, y = bed_sim, col = "Simulated bed")) +
    # geom_line(aes(y = bed_basis, col = "Fitted bed basis")) +
    # geom_line(aes(y = bedmachine, col = "BedMachine"), linetype = "dashed") +
    geom_point(data = bed_obs_df, aes(x = loc/1000, y = bed_elev), size = 2) +
    theme_bw() +
    xlab("Distance along flowline (km)") +
    ylab("Bed elevation (m)") +
    xlim(c(0, 180)) +
    # scale_color_manual(values = c("Simulated bed" = "black", "Fitted bed basis" = "red", 
                                #   "Bedmachine" = "blue", "Bed observations" = "black")) +
    theme(text = element_text(size = 24), legend.title = element_blank())

png(file = paste0("./plots/steady_state/bed_sim_steady_state_", data_date, ".png"), width = 1500, height = 600, res = 150)
print(bed_plot)
dev.off()

## Plot basis function coefficients
png(file = paste0("./plots/steady_state/bed_basis_coefs_steady_state_", data_date, ".png"), width = 800, height = 600)
plot(t(bed_basis$basis_coefs), type = "l", 
    xlab = "Basis function index", ylab = "Coefficient value")
# abline(h = 0, lty = 2)
dev.off()

## Simulate friction coefficient
print("Simulating friction coefficient...")

if (use_prior_mean) {
    fric_sim <- rep(0.02, length(flowline_dist))    
} else {
    fric_sim <- simulate_friction2(
    nsim = 1, domain = flowline_dist) #,
}

png(file = paste0("./plots/steady_state/friction_coef_", data_date, ".png"), width = 800, height = 600)
plot(flowline_dist/1000, fric_sim, type = "l", 
    xlab = "Distance along flowline (km)", ylab = "Friction coefficient (Pa s^(1/3) m^(-1/3))")
dev.off()

## Grounding line position
gl_pos <- qread(file = paste0(data_dir, "grounding_line/gl_pos.qs"))
gl_ind <- gl_pos$ind

## Surface elevation
surf_elev_mat <- qread("./data/surface_elev/surf_elev_mat.qs") # this is on grounded ice only

## Initial thickness
# se_grounded <- na.omit(rowMeans(surf_elev_mat)) # Use surface elevation in the year 2000 to initialise ice thickness
se_grounded <- na.omit(surf_elev_mat[, 1]) # Use surface elevation in the year 2000 to initialise ice thickness

H_ini <- se_grounded - bed_sim[1:length(se_grounded)]
length_shelf <- J - length(se_grounded)

H_gl <- - bed_sim[(gl_ind+1)] * params$rho_w / params$rho_i #- 100 # minus an offset to satisfy flotation condition 
H_shelf <- H_gl * exp(-0.002*seq(0, length_shelf-1))

H_ini_all <- c(H_ini, H_shelf)

z <- get_surface_elev(H = H_ini_all, b = bed_sim, z0 = 0, rho = params$rho_i, rho_w = params$rho_w, include_GL = TRUE)

png(file = paste0("./plots/steady_state/initial_thickness_", data_date, ".png"), width = 800, height = 600)
plot(flowline_dist/1000, z, type = "l")
abline(v = flowline_dist[length(se_grounded)]/1000, lty = 2, col = "red")
dev.off()

## Velocity
vel_mat <- qread("./data/velocity/vel_smoothed.qs")
years <- ncol(vel_mat)
vel_curr <- rowMeans(vel_mat[, (years-5):years]) # average over the last 10 years

## Smooth the velocity out with gam()
vel_df <- data.frame(flowline_dist = flowline_dist, vel = vel_curr)
vel_data <- vel_df %>% filter(!is.na(vel))
vel_missing <- vel_df %>% filter(is.na(vel))

gam_fit <- gam(vel ~ s(flowline_dist, k = 20), data = vel_data)

# Predict at missing locations (works even if outside observed range)
vel_pred <- predict(
  gam_fit,
  newdata = data.frame(flowline_dist = vel_missing$flowline_dist)
)
vel_missing$vel <- vel_pred

vel_curr_smooth <- rbind(vel_data, vel_missing) %>%
  arrange(flowline_dist) %>%
  pull(vel)

## SMB data
smb_data_racmo <- qread(file = paste0(data_dir, "/SMB/flowline_landice_smb.qs")) ## from 1979 to 2016
smb_avg <- colMeans(smb_data_racmo, na.rm = T)
params$as <- smb_avg # surface accumulation rate (m/s)
params$ab <- 0 # melt rate (m/s) -- no melt for now, just let the ice sheet grow

if (rerun_steady_state) {
    print('Running model to steady state...')
    
    steady_state <- solve_ssa_nl(domain = flowline_dist, 
                            bedrock = bed_sim, 
                            friction_coef = fric_sim * 1e6 * params$secpera^(1 / params$n), 
                            phys_params = params,
                            # tol = 1e-04, #m/yr 
                            years = 10,
                            steps_per_yr = 100, 
                            add_process_noise = F,
                            # thickness_bc = 3500,
                            ini_thickness = H_ini_all,
                            ini_velocity = vel_curr_smooth,
                            use_relaxation = use_relaxation,
                            # relax_years = 10,
                            observed_thickness = H_ini_all,
                            plot_ice_geometry = T
                        )

    qsave(steady_state, file = paste0(data_dir, "training_data/steady_state/steady_state_", data_date, ".qs"))
   
} else {
    steady_state <- qread(file = paste0(data_dir, "training_data/steady_state/steady_state_", data_date, ".qs"))
}

n_years_steady <- ncol(steady_state$all_top_surface) - 1
png(file = paste0("./plots/steady_state/steady_state_", data_date, ".png"), width = 1000, height = 1200, res = 150)

par(mfrow = c(2,1))
matplot(flowline_dist/1000, surf_elev_mat, type = "l", col = "grey", ylim = c(0, 1500),
    xlab = "Distance along flowline (km)", ylab = "Elevation (m)", 
    main = paste0("Steady state after ", n_years_steady, " years"))
lines(flowline_dist/1000, steady_state$current_top_surface, col = "black", lty = 1)
# lines(flowline_dist/1000, relaxation$current_top_surface, col = "red")
legend("topright", legend = c(paste0("Simulated steady-state"), "Observed"), 
    col = c("black", "grey"), lty = 1, bty = "n")

matplot(flowline_dist/1000, vel_mat, type = "l", col = "grey", ylim = c(0, 4000),
    xlab = "Distance along flowline (km)", ylab = "Velocity (m/a)")
lines(flowline_dist/1000, steady_state$current_velocity, col = "black", lty = 1)
# lines(flowline_dist/1000, steady_state$current_velocity, col = "salmon")
# lines(flowline_dist/1000, relaxation$current_velocity, col = "red")
legend("topleft", legend = c(paste0("Simulated steady-state"), "Observed"), 
    col = c("black", "grey"), lty = 1, bty = "n")
dev.off()





