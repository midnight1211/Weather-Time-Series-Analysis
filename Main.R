# ==============================================================================
# STAT 4848: Final Project - Advanced Youngstown Weather Analysis
# Author: David Vuksanovich
# ==============================================================================
library(tidyverse)
library(fpp3)
library(zoo)
library(fable)

# 1. DATA INGESTION & CLEANING
if (!file.exists("4280832.csv")) stop("4280832.csv not found.")

weather_ts <- read.csv("4280832.csv") |>
  filter(grepl("YOUNGSTOWN WARREN REGIONAL AIRPORT", NAME)) |>
  mutate(DATE = as.Date(DATE)) |>
  as_tsibble(index = DATE) |>
  fill_gaps() |>
  index_by(Month = yearmonth(DATE)) |>
  summarise(
    Avg_Max_Temp = mean(TMAX, na.rm = TRUE),
    Total_PRCP    = sum(PRCP, na.rm = TRUE) + 0.001
  ) |>
  mutate(
    Avg_Max_Temp = zoo::na.approx(Avg_Max_Temp, na.rm = FALSE),
    Total_PRCP    = zoo::na.approx(Total_PRCP, na.rm = FALSE)
  )

# 2. TEMPERATURE MODELING
temp_fit <- weather_ts |>
  model(
    harmonic = ARIMA(Avg_Max_Temp ~ fourier(K = 2) + PDQ(0, 0, 0)),
    harmonic2 = ARIMA(Avg_Max_Temp ~ fourier(K = 3) + PDQ(0, 0, 0)),
    ets      = ETS(Avg_Max_Temp)
  )

# 3. PRECIPITATION MODELING
prcp_fit <- weather_ts |>
  model(
    prcp_arima = ARIMA(log(Total_PRCP) ~ trend() + season()),
    prcp_reg   = ARIMA(log(Total_PRCP) ~ Avg_Max_Temp)
  )

# 4. CROSS-VALIDATION
cv_accuracy <- weather_ts |>
  stretch_tsibble(.init = 48, .step = 12) |>
  model(
    ets = ETS(Avg_Max_Temp),
    arima = ARIMA(Avg_Max_Temp)
  ) |>
  forecast(h = 1) |>
  accuracy(weather_ts)

# 5. FORECASTING STRATEGY
temp_fc <- temp_fit |> forecast(h = "2 years")

temp_future <- temp_fc |>
  filter(.model == "harmonic") |>
  as_tibble() |>
  select(Month, .mean) |>
  rename(Avg_Max_Temp = .mean) |>
  as_tsibble(index = Month)

# Generate Precipitation Forecast using the predicted temperature data
prcp_fc <- prcp_fit |> forecast(new_data = temp_future)

# 6. VISUALIZATION
p1 <- temp_fc |>
  filter(.model == "harmonic") |>
  autoplot(weather_ts) +
  labs(title = "Temperature Forecast: Harmonic ARIMA")

p2 <- temp_fc |>
  filter(.model == "harmonic2") |>
  autoplot(weather_ts) +
  labs(title = "Temperature Forecast: Harmonic ARIMA (K = 3)")

p3 <- prcp_fc |>
  filter(.model == "prcp_reg") |>
  autoplot(weather_ts) +
  labs(title = "Precipitation Forecast: Dynamic Regression")

print(p1)
print(p2)
print(p3)

# 7. EXPORT
save(weather_ts, temp_fit, prcp_fit, temp_fc, prcp_fc, file = "vuksanovich_final.RData")
cat("\n--- Analysis Complete ---\n")

# ==============================================================================
# MODEL REPORTING & COEFFICIENT ANALYSIS
# ==============================================================================

# 1. Extracting Coefficients safely
temp_coefs <- tidy(temp_fit)
prcp_coefs <- tidy(prcp_fit)

# 2. Extracting Temperature Coefficients
harmonic_table <- temp_coefs |>
  filter(.model == "harmonic") |>
  select(term, estimate, std.error, any_of(c("statistic", "t.stat")), p.value)

harmonic2_table <- temp_coefs |>
  filter(.model == "harmonic2") |>
  select(term, estimate, std.error, any_of(c("statistic", "t.stat")), p.value)

cat("\n--- TEMPERATURE MODEL (HARMONIC) COEFFICIENTS ---\n")
print(harmonic_table)
print(harmonic2_table)

# 3. Extracting Precipitation Coefficients
reg_table <- prcp_coefs |>
  filter(.model == "prcp_reg") |>
  select(term, estimate, std.error, any_of(c("statistic", "t.stat")), p.value)

cat("\n--- PRECIPITATION REGRESSION COEFFICIENTS ---\n")
print(reg_table)

# 4. Model Fit Metrics (AICc, BIC)
model_comparison <- bind_rows(
  glance(temp_fit) |> mutate(Response = "Temperature"),
  glance(prcp_fit) |> mutate(Response = "Precipitation")
) |>
  select(Response, .model, AIC, AICc, BIC)

cat("\n--- MODEL PERFORMANCE METRICS ---\n")
print(model_comparison)