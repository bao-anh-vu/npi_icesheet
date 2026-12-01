## Linear Gaussian example
rm(list = ls())
## theta = (atanh(phi), log(sigma_eta^2), log(sigma_eps^2))
# Load packages
library(NeuralEstimators)
library(JuliaConnectoR)
library(ggplot2)
library(dplyr)
library(tidyr)

use_gpu <- F

if (use_gpu) {
  juliaEval('using CUDA, cuDNN, NeuralEstimators, Flux')
} else {
  juliaEval('using NeuralEstimators, Flux')
}
 
# Sampling from the prior 
# K: number of samples to draw from the prior
sampler <- function(K) {
  mu <- c(0, 0, 0)
  sigma <- c(1, 1, 1)
  Theta <- t(matrix(rnorm(K*3, mean = mu, sd = sigma), byrow = TRUE, nrow = K))
  return(Theta)
  # return(list(phi = phi, sigma_eta = sigma_eta, sigma_eps = sigma_eps))
}

transform_theta <- function(Theta) {
  phi <- tanh(Theta[1])
  sigma_eta <- sqrt(exp(Theta[2]))
  sigma_eps <- sqrt(exp(Theta[3]))
  return(c(phi, sigma_eta, sigma_eps))
}

K <- 50000
theta_train <- sampler(K)
theta_val   <- sampler(K/10)
d <- nrow(theta_train) # dimension of the parameter vector

# Simulation from the statistical model
# Theta: a matrix of parameters drawn from the prior
T <- 100
simulator <- function(Theta, T) {
  phi <- tanh(Theta[1])
  sigma_eta <- sqrt(exp(Theta[2]))
  sigma_eps <- sqrt(exp(Theta[3]))
  x <- c()
  x[1] <- rnorm(1, mean = 0, sd = sqrt(sigma_eta^2 / (1 - phi^2)))
  # T <- 1000
  for (t in 2:T) {
    x[t] <- phi * x[t-1] + rnorm(1, mean = 0, sd = sigma_eta)
  }
  y <- x + rnorm(T, mean = 0, sd = sigma_eps)
  return(y)
  # apply(Theta, 2, function(theta) t(rnorm(m, theta[1], theta[2])), simplify = FALSE)
}

# m <- 30
Z_train <- apply(theta_train, 2, simulator, T = T)
Z_val <- apply(theta_val, 2, simulator, T = T)
Z_train_arr <- array(Z_train, dim = c(T, 1, K))
Z_val_arr <- array(Z_val, dim = c(T, 1, K/10))

# Z_train_ls <- lapply(1:ncol(Z_train), function(j) matrix(Z_train[, j], nrow = T))
# Z_val_ls <- lapply(1:ncol(Z_val), function(j) matrix(Z_val[, j], nrow = T))

# Z_train <- simulator(theta_train, m)
# Z_val   <- simulator(theta_val, m)

# Initialise the estimator
# estimator_gauss <- juliaLet(
#   paste0('
#   n = ', T, '   # dimension of each data replicate (univariate)
#   num_summaries = 5*d  # number of learned summary statistics
#   
#   # Distribution used to approximate the posterior (see https://msainsburydale.github.io/NeuralEstimators.jl/dev/API/approximatedistributions)
#   q = GaussianMixture(d, num_summaries, num_components = 1)
# 
#   # Summary network: transforms data into learned summary statistics
#   psi = Chain(Dense(n, 128, gelu), Dense(128, 64, gelu), Dense(64, 64, gelu))
#   phi = Chain(Dense(64, 64, gelu), Dense(64, num_summaries))
#   network = DeepSet(psi, phi)
#   
#   # Wrap the distribution and summary network as a PosteriorEstimator
#   estimator = PosteriorEstimator(network, q)
# '), d = d)

# estimator_nf <- juliaLet(
#   paste0('
#   n = ', T, '  # dimension of each data replicate (univariate)
#   num_summaries = 5*d  # number of learned summary statistics
#   
#   # Distribution used to approximate the posterior (see https://msainsburydale.github.io/NeuralEstimators.jl/dev/API/approximatedistributions)
#   q = NormalisingFlow(d, num_summaries)
# 
#   # Summary network: transforms data into learned summary statistics
#   psi = Chain(Dense(n, 128, gelu), Dense(128, 64, gelu), Dense(64, 64, gelu))    
#   phi = Chain(Dense(64, 64, gelu), Dense(64, num_summaries))          
#   network = DeepSet(psi, phi)
#   
#   # Wrap the distribution and summary network as a PosteriorEstimator
#   estimator = PosteriorEstimator(network, q)
# '), d = d)

## Another attempt at Gaussian approx, this time with a CNN
estimator_gauss_cnn <- juliaLet(
  paste0('
  n = ', T, '   # dimension of each data replicate (univariate)
  num_summaries = 3*d # number of learned summary statistics
  
  # Distribution used to approximate the posterior (see https://msainsburydale.github.io/NeuralEstimators.jl/dev/API/approximatedistributions)
  q = GaussianMixture(d, num_summaries, num_components = 1)

  feature_extractor = Chain(
      Conv((5,), 1 => 32, pad=SamePad(), relu),
      MaxPool((2,)),
      Conv((3,), 32 => 64, pad=SamePad(), relu),
      MaxPool((2,)),
      Conv((2,), 64 => 128, pad=SamePad(), relu),
      MaxPool((2,)),
      Flux.flatten
  )
  
  dummy = rand(Float32, 100, 1, 1)
  
  n_features = size(feature_extractor(dummy), 1)
  
  println("(Gauss) n_features = ", n_features)
  println("(Gauss) num_summaries = ", num_summaries)
  println("Num dist parameters = ", numdistributionalparams(q))
  
  network = Chain(
      feature_extractor,
      Dropout(0.25),
      Dense(n_features, num_summaries)
  )
  
  # Wrap the distribution and summary network as a PosteriorEstimator
  estimator = PosteriorEstimator(network, q)
'), d = d)

estimator_nf_cnn <- juliaLet(
  paste0('
  n = ', T, '   # dimension of each data replicate (univariate)
  num_summaries = 3*d # number of learned summary statistics
  
  # Distribution used to approximate the posterior (see https://msainsburydale.github.io/NeuralEstimators.jl/dev/API/approximatedistributions)
  q = NormalisingFlow(d, num_summaries)

  feature_extractor = Chain(
      Conv((5,), 1 => 32, pad=SamePad(), relu),
      MaxPool((2,)),
      Conv((3,), 32 => 64, pad=SamePad(), relu),
      MaxPool((2,)),
      Conv((2,), 64 => 128, pad=SamePad(), relu),
      MaxPool((2,)),
      Flux.flatten
  )
  
  dummy = rand(Float32, 100, 1, 1)
  
  n_features = size(feature_extractor(dummy), 1)
  
  network = Chain(
      feature_extractor,
      Dropout(0.25),
      Dense(n_features, num_summaries)
  )
  
  println("(NF) n_features = ", n_features)
  println("(NF) num_summaries = ", num_summaries)
  println("Num dist parameters = ", numdistributionalparams(q))
  
  # Wrap the distribution and summary network as a PosteriorEstimator
  estimator = PosteriorEstimator(network, q)
'), d = d)

# Train the estimator 
# estimator_gauss <- train(estimator_gauss,   
#                          theta_train = theta_train,
#                          theta_val   = theta_val,
#                          Z_train = Z_train_ls,
#                          Z_val   = Z_val_ls)


estimator_gauss <- train(estimator_gauss_cnn,   
                         theta_train = theta_train,
                         theta_val   = theta_val,
                         Z_train = Z_train_arr,
                         Z_val   = Z_val_arr)

estimator_nf <- train(estimator_nf_cnn,
                       theta_train = theta_train,
                       theta_val   = theta_val,
                        Z_train = Z_train_arr,
                        Z_val   = Z_val_arr)

# Assess the estimator 
n_test <- 500
theta_test <- sampler(n_test)
Z_test     <- apply(theta_test, 2, simulator, T = T) #simulator(theta_test, m)
# Z_test_ls <- lapply(1:ncol(Z_test), function(j) matrix(Z_test[, j], nrow = T))
Z_test_arr <- array(Z_test, dim = c(T, 1, n_test))

# assessment_gauss <- assess(estimator_gauss, theta_test, Z_test_ls)
assessment_gauss <- assess(estimator_gauss, theta_test, Z_test_arr)
plotestimates(assessment_gauss)
assessment_gauss$estimates # point estimates (posterior mean)

assessment_nf <- assess(estimator_nf, theta_test, Z_test_arr)
plotestimates(assessment_nf)
assessment_nf$estimates # point estimates (posterior mean)

# Posterior samples over the test set
# theta_test_samples <- sampleposterior(estimator, Z_test_ls) 
# theta_test_samples[[1]] # posterior samples for the first test data set
# theta_test_samples[[2]] # posterior samples for the second test data set

# Applying to observed data
true_phi <- 0.9
true_sigma_eta <- 0.7
true_sigma_eps <- 0.5
true_params <- c(true_phi, true_sigma_eta, true_sigma_eps)
true_theta <- c(atanh(true_phi), log(true_sigma_eta^2), log(true_sigma_eps^2))
Z     <- simulator(as.matrix(true_theta), T = T)       # pretend that this is observed data
# Z_ls <- list(matrix(Z, nrow = T))
Z_ls <- array(Z, dim = c(T, 1, 1))
theta_posterior_gauss <- sampleposterior(estimator_gauss, Z_ls, N = 10000) 
theta_posterior_nf <- sampleposterior(estimator_nf, Z_ls, N = 10000)
theta_posterior_gauss_trans <- apply(theta_posterior_gauss, 2, transform_theta)
theta_posterior_nf_trans <- apply(theta_posterior_nf, 2, transform_theta)

theta_prior_trans <- apply(theta_train, 2, transform_theta)
theta_prior_trans <- theta_prior_trans[, sample(1:K, 10000)] # just select 1000 samples
apply(theta_prior_trans, 1, mean)
apply(theta_posterior_gauss_trans, 1, mean)
apply(theta_posterior_nf_trans, 1, mean)

## Turn into dataframe for plotting

# par(mfrow = c(1, 3))
# for (param in 1:3) {
#   plot(density(theta_prior_trans[param, ]), col = "grey", main = "Density plot")
#   lines(density(theta_posterior_gauss_trans[param, ]), col = "salmon")
#   lines(density(theta_posterior_nf_trans[param, ]), col = "royalblue")
#   abline(v = true_params[param], lty = 2)  
# }

## ggplot version
param_names <- c("phi", "sigma[eta]", "sigma[epsilon]")
df_true <- data.frame(param = param_names, 
                      value = c(true_phi, true_sigma_eta, true_sigma_eps))

prior_samps <- c(t(theta_prior_trans))
gauss_post_samps <- c(t(theta_posterior_gauss_trans))
nf_post_samps <- c(t(theta_posterior_nf_trans))

df <- data.frame(#prior = prior_samps,
                 gauss = gauss_post_samps,
                 nf = nf_post_samps)
# df$n <- rep(1:10000, 3)
df$param <- rep(param_names, each = 10000)

df_long <- df %>% pivot_longer(names_to = "Posterior", 
                               values_to = "value", 
                               cols = -param) %>% 
  mutate(#Posterior = as.factor(Posterior),
         Posterior = recode(as.factor(Posterior),
                            "gauss" = "Gaussian", "nf" = "Normalising Flows"))

posterior_plot <- df_long %>% ggplot() + 
  geom_density(aes(x = value, color = Posterior)) + 
  geom_vline(data = df_true, aes(xintercept = value), linetype = 2) +
  facet_wrap(~param, scales = "free", labeller = label_parsed) + 
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 20),
        panel.spacing = unit(1, "cm"))

ggsave("~/SSA_model/CNN/minisim/posterior_plot.png", posterior_plot, 
       width = 10, height = 5)
