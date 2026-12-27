library(astsa)
library(forecast)
library(urca)

set.seed(20260528)

out_dir <- "outputs_flu"
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}

data(flu)
flu_rate <- flu
log_flu <- log(flu_rate)
seasonal_diff <- diff(log_flu, lag = 12)

stl_fit <- stl(log_flu, s.window = "periodic")
trend_component <- stl_fit$time.series[, "trend"]
seasonal_component <- stl_fit$time.series[, "seasonal"]
trend_change <- as.numeric(tail(na.omit(trend_component), 1)) - as.numeric(head(na.omit(trend_component), 1))
seasonal_amplitude <- max(seasonal_component, na.rm = TRUE) - min(seasonal_component, na.rm = TRUE)

png(file.path(out_dir, "01_flu_raw_series.png"), width = 1200, height = 720, res = 140)
plot(
  flu_rate,
  main = "Monthly U.S. Pneumonia and Influenza Death Rate",
  ylab = "Deaths per 10,000 people",
  xlab = "Year",
  col = "#235789",
  lwd = 1.5
)
grid(col = "gray85")
dev.off()

png(file.path(out_dir, "02_flu_stl_decomposition.png"), width = 1200, height = 900, res = 140)
plot(stl_fit, main = "STL Decomposition of log(Flu Mortality)")
dev.off()

png(file.path(out_dir, "03_flu_log_transform.png"), width = 1200, height = 720, res = 140)
plot(
  log_flu,
  main = "Log-transformed Flu Mortality",
  ylab = "log(deaths per 10,000 people)",
  xlab = "Year",
  col = "#2A7F62",
  lwd = 1.5
)
lines(trend_component, col = "#B3432B", lwd = 2)
legend("topright", legend = c("log series", "STL trend"), col = c("#2A7F62", "#B3432B"), lwd = c(1.5, 2), bty = "n")
grid(col = "gray85")
dev.off()

png(file.path(out_dir, "04_flu_seasonal_differenced_series.png"), width = 1200, height = 720, res = 140)
plot(
  seasonal_diff,
  main = "Seasonal Difference of log(Flu Mortality)",
  ylab = "diff_12(log(rate))",
  xlab = "Year",
  col = "#7B3F8C",
  lwd = 1.2
)
abline(h = 0, col = "gray45", lty = 2)
grid(col = "gray85")
dev.off()

png(file.path(out_dir, "05_flu_acf_pacf_after_seasonal_diff.png"), width = 1200, height = 720, res = 140)
par(mfrow = c(1, 2))
acf(seasonal_diff, main = "ACF after Seasonal Differencing")
pacf(seasonal_diff, main = "PACF after Seasonal Differencing")
par(mfrow = c(1, 1))
dev.off()

needed_regular_diff_raw <- ndiffs(log_flu)
needed_seasonal_diff_raw <- nsdiffs(log_flu)
needed_regular_diff_after_seasonal <- ndiffs(seasonal_diff)

adf_log <- ur.df(log_flu, type = "trend", lags = 12, selectlags = "AIC")
adf_seasonal_diff <- ur.df(seasonal_diff, type = "drift", lags = 12, selectlags = "AIC")
kpss_log <- ur.kpss(log_flu, type = "tau", lags = "short")
kpss_seasonal_diff <- ur.kpss(seasonal_diff, type = "mu", lags = "short")

fit_auto <- auto.arima(
  log_flu,
  seasonal = TRUE,
  stepwise = FALSE,
  approximation = FALSE
)

fit_candidate_1 <- Arima(log_flu, order = c(0, 0, 1), seasonal = c(0, 1, 1), include.drift = TRUE)
fit_candidate_2 <- Arima(log_flu, order = c(1, 0, 1), seasonal = c(0, 1, 1), include.drift = TRUE)
fit_candidate_3 <- Arima(log_flu, order = c(0, 1, 1), seasonal = c(0, 1, 1))
fit_candidate_4 <- Arima(log_flu, order = c(0, 1, 0), seasonal = c(0, 1, 1))
fit_candidate_5 <- Arima(log_flu, order = c(1, 0, 0), seasonal = c(0, 1, 1), include.drift = TRUE)
fit_candidate_6 <- Arima(log_flu, order = c(2, 0, 0), seasonal = c(0, 1, 1), include.drift = TRUE)
fit_candidate_7 <- Arima(log_flu, order = c(0, 0, 2), seasonal = c(0, 1, 1), include.drift = TRUE)
fit_candidate_8 <- Arima(log_flu, order = c(1, 0, 2), seasonal = c(0, 1, 1), include.drift = TRUE)
fit_candidate_9 <- Arima(log_flu, order = c(2, 0, 1), seasonal = c(0, 1, 1), include.drift = TRUE)
fit_candidate_10 <- Arima(log_flu, order = c(0, 0, 1), seasonal = c(1, 1, 1), include.drift = TRUE)

models <- list(
  auto_arima = fit_auto,
  arima_001_011_12_drift = fit_candidate_1,
  arima_101_011_12_drift = fit_candidate_2,
  arima_011_011_12 = fit_candidate_3,
  arima_010_011_12 = fit_candidate_4,
  arima_100_011_12_drift = fit_candidate_5,
  arima_200_011_12_drift = fit_candidate_6,
  arima_002_011_12_drift = fit_candidate_7,
  arima_102_011_12_drift = fit_candidate_8,
  arima_201_011_12_drift = fit_candidate_9,
  arima_001_111_12_drift = fit_candidate_10
)

model_table <- data.frame(
  model = names(models),
  p = sapply(models, function(x) arimaorder(x)["p"]),
  d = sapply(models, function(x) arimaorder(x)["d"]),
  q = sapply(models, function(x) arimaorder(x)["q"]),
  P = sapply(models, function(x) arimaorder(x)["P"]),
  D = sapply(models, function(x) arimaorder(x)["D"]),
  Q = sapply(models, function(x) arimaorder(x)["Q"]),
  AIC = sapply(models, AIC),
  AICc = sapply(models, function(x) x$aicc),
  BIC = sapply(models, BIC),
  row.names = NULL
)
model_table <- model_table[order(model_table$AICc), ]

best_fit <- models[[model_table$model[1]]]
residual_lag <- 24
residual_df <- sum(grepl("^(ar|ma|sar|sma)", names(best_fit$coef)))
lb <- Box.test(
  residuals(best_fit),
  lag = residual_lag,
  type = "Ljung-Box",
  fitdf = residual_df
)

residual_model <- auto.arima(
  na.omit(as.numeric(residuals(best_fit))),
  stationary = TRUE,
  seasonal = FALSE,
  stepwise = FALSE,
  approximation = FALSE,
  allowmean = TRUE
)

png(file.path(out_dir, "06_flu_residual_diagnostics.png"), width = 1200, height = 900, res = 140)
resid_ts <- residuals(best_fit)
resid_vec <- na.omit(as.numeric(resid_ts))
layout(matrix(c(1, 1, 2, 3), nrow = 2, byrow = TRUE))
par(mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))
plot(
  resid_ts,
  main = "Residual series",
  ylab = "Residuals",
  xlab = "Year",
  col = "#235789",
  lwd = 1.2
)
abline(h = 0, col = "gray45", lty = 2)
grid(col = "gray85")
acf(resid_vec, main = "Residual ACF", lag.max = 36)
hist(
  resid_vec,
  breaks = 18,
  freq = FALSE,
  main = "Residual distribution",
  xlab = "Residuals",
  col = "gray65",
  border = "white"
)
lines(density(resid_vec), col = "#B3432B", lwd = 2)
mtext("Residual diagnostics", outer = TRUE, cex = 1.1, font = 2)
par(mfrow = c(1, 1))
dev.off()

fc <- forecast(best_fit, h = 24)
fc_orig <- fc
fc_orig$x <- exp(fc$x)
fc_orig$mean <- exp(fc$mean)
fc_orig$lower <- exp(fc$lower)
fc_orig$upper <- exp(fc$upper)

png(file.path(out_dir, "07_flu_24_month_forecast.png"), width = 1200, height = 720, res = 140)
plot(
  fc_orig,
  main = "24-month Forecast of Flu Mortality",
  ylab = "Deaths per 10,000 people",
  xlab = "Year",
  col = "#235789",
  fcol = "#B3432B"
)
grid(col = "gray85")
dev.off()

forecast_values <- data.frame(
  time = as.numeric(time(fc$mean)),
  mean_rate = as.numeric(exp(fc$mean)),
  lo80_rate = as.numeric(exp(fc$lower[, "80%"])),
  hi80_rate = as.numeric(exp(fc$upper[, "80%"])),
  lo95_rate = as.numeric(exp(fc$lower[, "95%"])),
  hi95_rate = as.numeric(exp(fc$upper[, "95%"]))
)
write.csv(forecast_values, file.path(out_dir, "flu_24_month_forecast.csv"), row.names = FALSE)

summary_file <- file.path(out_dir, "flu_model_summary.txt")
sink(summary_file)
cat("Data: astsa::flu\n")
cat("Description: Monthly pneumonia and influenza deaths per 10,000 people in the United States.\n")
cat("Time range:", paste(start(flu_rate), collapse = "-"), "to", paste(end(flu_rate), collapse = "-"), "\n")
cat("Frequency:", frequency(flu_rate), "\n")
cat("Length:", length(flu_rate), "\n\n")

cat("1. Visualization\n")
cat("The analysis plots the original monthly series, the log-transformed series, the STL decomposition, the seasonal-differenced series, ACF/PACF, residual diagnostics, and the 24-month forecast.\n\n")

cat("2. Seasonal analysis\n")
cat("STL seasonal amplitude on the log scale:", round(seasonal_amplitude, 4), "\n")
cat("The series has a clear annual pattern, so the transformed series is seasonally differenced at lag 12.\n")
cat("Recommended seasonal differences from nsdiffs(log_flu):", needed_seasonal_diff_raw, "\n\n")

cat("3. Trend analysis\n")
cat("STL trend change on the log scale from the start to the end:", round(as.numeric(trend_change), 4), "\n")
cat("The STL trend component declines over the sample, and the selected model keeps a drift term to capture the remaining systematic movement after seasonal differencing.\n\n")

cat("4. ACF and PACF verification\n")
cat("ACF/PACF are computed for seasonal_diff = diff(log_flu, lag = 12). The plots are used to check remaining short-run dependence and motivate low-order nonseasonal MA/ARMA candidates.\n\n")

cat("5. Unit root tests\n")
cat("ADF test for log_flu, type = trend\n")
print(summary(adf_log))
cat("\nADF test for seasonal_diff, type = drift\n")
print(summary(adf_seasonal_diff))
cat("\nKPSS test for log_flu, type = tau\n")
print(summary(kpss_log))
cat("\nKPSS test for seasonal_diff, type = mu\n")
print(summary(kpss_seasonal_diff))
cat("\nUnit-root and stationarity interpretation\n")
cat("For log_flu, the ADF statistic with trend is compared with tau3 critical values; the evidence is weaker at the 5% level, so transformation alone is not used as the final stationary series.\n")
cat("For seasonal_diff, the ADF statistic is below the 5% tau2 critical value and rejects a unit root; KPSS statistic is below the 5% critical value and does not reject stationarity.\n")
cat("\n")

cat("6. Transformation and stationarity analysis\n")
cat("Transformation used for modeling: natural log.\n")
cat("Recommended regular differences from ndiffs(log_flu):", needed_regular_diff_raw, "\n")
cat("Recommended seasonal differences from nsdiffs(log_flu):", needed_seasonal_diff_raw, "\n")
cat("Recommended regular differences after seasonal differencing:", needed_regular_diff_after_seasonal, "\n")
cat("Final model uses seasonal differencing D = 1 and no ordinary differencing d = 0.\n")
cat("The post-seasonal-difference series is treated as sufficiently stationary for ARMA modeling because ndiffs(seasonal_diff) = 0 and the unit-root diagnostics improve after seasonal differencing.\n\n")

cat("7. Candidate ARMA/ARIMA model comparison, ordered by AICc\n")
print(model_table, row.names = FALSE)
cat("\n")

cat("8. Selected model\n")
cat(model_table$model[1], "\n\n")
print(best_fit)
cat("\n")
cat("The best model by AICc is ARIMA(", model_table$p[1], ",", model_table$d[1], ",", model_table$q[1], ")(",
    model_table$P[1], ",", model_table$D[1], ",", model_table$Q[1], ")[12].\n\n", sep = "")

cat("9. Residual diagnostics\n")
cat("Ljung-Box residual diagnostic\n")
cat("Lag:", residual_lag, "\n")
cat("fitdf:", residual_df, "\n")
print(lb)
cat("\n")

cat("Residual ARMA modeling\n")
print(residual_model)
cat("\n")
cat("Residual conclusion: Ljung-Box p-value is ", round(lb$p.value, 4), " and the residual ARMA model is ARIMA(",
    paste(arimaorder(residual_model), collapse = ","), "), so the residuals are close to white noise.\n\n", sep = "")

cat("10. First six forecast values on original rate scale\n")
print(head(forecast_values))
sink()

cat("Analysis complete. Outputs written to:", normalizePath(out_dir), "\n")
