require(R2jags)
require(ggplot2)
require(cowplot)   # for inset
require(grid)

source("https://raw.githubusercontent.com/RafaelSdeSouza/Bayes_ESTEC/refs/heads/master/Day_2/auxiliar_functions/jagsresults.R")

# --- NEW: define the new velocity dispersion and normalize to obsx scale
sigma_new <- 158.08                   # km/s
sigma_err   <- 11.73

obsx_new    <- log10(sigma_new/200)                     # ≈ -0.10215
errx_new    <- (sigma_err/sigma_new)/log(10) 

# Data
path_to_data = "https://raw.githubusercontent.com/astrobayes/BMAD/master/data/Section_10p1/M_sigma.csv"
MS <- read.csv(path_to_data, header = TRUE)

# Identify variables
N    <- nrow(MS)
obsx <- MS$obsx             # log10(sigma/200)
errx <- MS$errx
obsy <- MS$obsy
erry <- MS$erry

# Prepare grid for the ribbon (unchanged)
M  = 500
xx = seq(from=min(obsx)-0.1, to=max(obsx)+0.1, length.out=M)

# Prepare data to JAGS (ADD x_new)
MS_data <- list(
  obsx = obsx, 
  obsy = obsy,
  errx = errx, 
  erry = erry,
  N = N, 
  M = M,
  xx = xx,
  obsx_new = obsx_new,
  errx_new = errx_new
)


# --- MODEL: add predictive node for the new point (y_new, mu_new) ---
NORM_errors <- "model{
  # Priors
  alpha ~ dnorm(0,1e-3)
  beta  ~ dnorm(0,1e-3)
  tau   ~ dgamma(1e-3,1e-3)
  epsilon <- 1/sqrt(tau)

  # Latent true x for training data
  for (i in 1:N){ x[i] ~ dnorm(0,1e-3) }

  # Likelihood with measurement errors
  for (i in 1:N){
    obsx[i] ~ dnorm(x[i], pow(errx[i], -2))
    obsy[i] ~ dnorm(y[i], pow(erry[i], -2))
    y[i]    ~ dnorm(mu[i], tau)
    mu[i]   <- alpha + beta*x[i]
  }

  # Posterior predictive over grid (for ribbons)
  for (j in 1:M){
    etax[j] <- alpha + beta*xx[j]
    mux[j]  <- etax[j]
    Yx[j]   ~ dnorm(mux[j], tau)
  }

  # --- NEW POINT with measurement error on x ---
  x_new_star ~ dnorm(0,1e-3)                           # latent true x
  obsx_new   ~ dnorm(x_new_star, pow(errx_new, -2))    # observed with known error
  mu_new     <- alpha + beta * x_new_star
  y_new      ~ dnorm(mu_new, tau)
}"


# Inits / parameters to save (ADD y_new, mu_new)
inits <- function(){
  list(alpha=runif(1,0,10), beta=runif(1,0,10))
}
params0 <- c("alpha","beta","epsilon","mux","y_new","mu_new","x_new_star")

# Fit
NORM_fit <- jags(
  data = MS_data,
  inits = inits,
  parameters.to.save = params0,
  model.file = textConnection(NORM_errors),
  n.chains = 3, n.iter = 50000, n.thin = 10, n.burnin = 30000
)

# Summaries
jagsresults(x=NORM_fit, params=c("alpha","beta","epsilon","y_new","mu_new"))

# --- Extract grid summaries for ribbons (as before)
yx <- jagsresults(x=NORM_fit, params=c("mux"))
normdata <- data.frame(obsx, obsy, errx, erry)
gdata <- data.frame(
  x = xx,
  mean = yx[,"mean"],
  lwr1 = yx[,"25%"], lwr2 = yx[,"2.5%"],
  upr1 = yx[,"75%"], upr2 = yx[,"97.5%"]
)


hdi <- function(x, credMass = 0.95){
  x <- sort(x); n <- length(x); m <- floor(credMass*n)
  spans <- x[(m+1):n] - x[1:(n-m)]
  i <- which.min(spans)
  c(x[i], x[i+m])
}




# scalars (ensure numeric)
y_lwr  <- as.numeric(quantile(y_new_samps, 0.025))
y_upr  <- as.numeric(quantile(y_new_samps, 0.975))
y_mean <- as.numeric(mean(y_new_samps))




# linear mass
MBH_samps <- 10^y_new_samps
M_med  <- as.numeric(median(MBH_samps))
M_mean <- as.numeric(mean(MBH_samps))
hdi_M  <- hdi(MBH_samps, 0.95)

# density computed in log10-space for smoothness, then mapped back to linear-x
dens_log <- density(log10(MBH_samps), n = 512, adjust = 1)
df_dens  <- data.frame(xlog = dens_log$x, dens = dens_log$y)
df_dens$M <- 10^df_dens$xlog

# subset for HDI fill (under the curve)
df_hdi <- subset(df_dens, M >= hdi_M[1] & M <= hdi_M[2])

# nice breaks at powers of 10 within the data range
log_min <- floor(log10(min(MBH_samps)))
log_max <- ceiling(log10(max(MBH_samps)))
brks    <- 10^(seq(log_min, log_max, by = 1))


# --- Build main plot with highlighted prediction for the new point
new_point_df <- data.frame(
  x      = obsx_new,
  x_min  = obsx_new - errx_new,
  x_max  = obsx_new + errx_new,
  y_mean = y_mean,
  y_lwr  = y_lwr,
  y_upr  = y_upr
)

p_main <- ggplot(normdata, aes(x=obsx, y=obsy)) +
  geom_point(colour="#de2d26", size=1, alpha=0.35) +
  geom_point(size=1.5, colour="red3") +
  geom_errorbar(aes(ymin=obsy-erry, ymax=obsy+erry),
                width=0.01, alpha=0.4, color="red3") +
  geom_errorbarh(aes(xmin=obsx-errx, xmax=obsx+errx),
                 alpha=0.4, color="red3") +
  # Ribbons (no y aesthetic!)
  geom_ribbon(data = gdata, aes(x = x, ymin = lwr1, ymax = upr1),
              alpha = 0.95, fill = "gray80", inherit.aes = FALSE) +
  geom_ribbon(data = gdata, aes(x = x, ymin = lwr2, ymax = upr2),
              alpha = 0.35, fill = "gray50", inherit.aes = FALSE) +
  geom_line(  data = gdata, aes(x = x, y = mean),
              colour = "gray25", linetype = "dashed", size = 1, inherit.aes = FALSE) +

  # --- NEW: highlight the predictive point with 95% CrI
  geom_errorbar(data=new_point_df,
                aes(x=x, y=y_mean,ymin=y_lwr, ymax=y_upr),
                width=0.00, color="magenta", linewidth=0.8) +
  
  geom_point(data=new_point_df, aes(x=x, y=y_mean),
             shape=24, size=3, fill="magenta", color="black") +
  annotate("text", x=x_new, y=new_point_df$y_upr + 0.05,
           label=sprintf("σ=%.1f km/s", sigma_new),
           hjust=1, vjust=0, size=4, color="magenta") +
  ylab(expression(log (M['\u25CF']/M['\u2299']))) +
  xlab(expression(log (sigma/200~km~s^{-1}))) +
  theme_bw() +
  theme(panel.grid = element_blank())

# --- NEW: inset density of posterior (choose log10 mass for clarity)
p_inset <- ggplot(data.frame(y=y_new_samps), aes(x=y)) +
  geom_histogram(fill="magenta",color="black") +
  xlab(expression(log(M['\u25CF']/M['\u2299']))) + ylab("") +
  theme_void(base_size = 9) +
  
  theme(
    axis.text.y    = element_blank(),
    axis.ticks.y = element_blank(),
    axis.title = element_text(size=8),
    axis.text  = element_text(size=7),
    plot.margin = margin(2,2,2,2)
  )

# Overlay inset at top-left
p_final <- ggdraw(p_main) +
  draw_plot(p_inset, x=0.1, y=0.60, width=0.38, height=0.35)

cairo_pdf("M_sigma.pdf")
print(p_final)
dev.off()


