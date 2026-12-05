# Start Usage for Any User
source("gtvlm_gauss_realdata.R")

my_time <- seq(1790, 1910, by = 10)
my_values <- c(3.929, 5.308, 7.240, 9.638, 12.866, 17.069, 23.192,
               31.443, 38.558, 50.156, 62.948, 75.995, 91.972)

# Plug in any numeric vectors (time, response) from your real dataset
res <- gtvlm_fit_forecast(
  time        = my_time,        # e.g., hours, days, or years
  response    = my_values,      # e.g., optical density, cell counts, population
  h.ahead     = 4,              # number of future steps to forecast (default = 4)
  dt          = NULL,           # auto-inferred from time spacing, or set e.g. dt = 1
  K_fixed     = NULL,           # set numeric value if carrying capacity K is known
  error_scale = "identity",     # use "log" for multiplicative counting noise
  conf_band   = FALSE,          # set TRUE for 95% parametric bootstrap bands
  plot        = TRUE,           # display observed data + fitted curve + forecast
  plot_rate   = TRUE,           # also display inferred Gaussian rate r(t)
  xlab        = "Time",
  ylab        = "Observed Growth",
  save_plot   = NULL            # e.g., "gtvlm_forecast.eps" or "gtvlm_forecast.png"
)

# Access returned tables and ggplot objects directly
res$parameters
res$metrics
res$predictions
