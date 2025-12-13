# ============================================
# 時系列予測 完全版
# 5単一モデル + 12ハイブリッドモデル（TBATS-Prophet含む）
# 3つのグラフとデータフレームのみ出力
# ============================================

rm(list = ls())

# ============================================
# 1. ライブラリ読み込み
# ============================================

library(conflicted)
library(tidyverse)
library(forecast)
library(forecastHybrid)
library(tseries)
library(prophet)
library(showtext)
library(tictoc)
conflicts_prefer(dplyr::filter)

font_add_google("Noto Sans JP", "notosans")
showtext_auto()

# ============================================
# 2. 設定パラメータ
# ============================================

target_fy <- 2025
vec_title <- c("売上")
file_path <- c("income.csv")
seed_num <- 1213

# 17モデル用の色（5単一 + 12ハイブリッド + 実績値）
model_colors <- c(
  # 単一モデル
  "SARIMA" = "#E41A1C",
  "ETS" = "#4DAF4A",
  "TBATS" = "#984EA3",
  "NNAR" = "#FF7F00",
  "Prophet" = "#377EB8",
  # TBATSなしハイブリッド（4種）
  "ARIMA-ETS" = "#A65628",
  "ARIMA-NNAR" = "#F781BF",
  "ETS-NNAR" = "#999999",
  "ARIMA-ETS-NNAR" = "#66C2A5",
  # TBATS含むハイブリッド（7種）
  "ARIMA-TBATS" = "#8DD3C7",
  "ETS-TBATS" = "#FFFFB3",
  "NNAR-TBATS" = "#BEBADA",
  "ARIMA-ETS-TBATS" = "#FB8072",
  "ARIMA-NNAR-TBATS" = "#80B1D3",
  "ETS-NNAR-TBATS" = "#FDB462",
  "ARIMA-ETS-NNAR-TBATS" = "#B3DE69",
  # Prophet含むハイブリッド（手動実装）
  "TBATS-Prophet" = "#BC80BD",
  # 実績値
  "実績値" = "black"
)

# ============================================
# 3. データ読み込みと前処理
# ============================================

# Prophet形式に統一（ds=日付, y=値）
data <- read_csv(file_path) |>
  rename(ds = 1, y = 2) |> 
  mutate(ds = ymd(ds))

start_ymd <- slice(data, 1) |> pull(ds)
end_ymd <- slice(data, nrow(data)) |> pull(ds)
start_ym <- year(start_ymd) * 100 + month(start_ymd)
end_ym <- year(end_ymd) * 100 + month(end_ymd)

# ============================================
# 元データの時系列グラフ
# ============================================

g_data_ts <- ggplot(data, aes(x = ds, y = y)) +
  geom_line(color = "#377EB8", linewidth = 0.8) +
  geom_point(color = "#377EB8", size = 1, alpha = 0.5) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y") +
  scale_y_continuous(labels = scales::comma) +
  labs(title = str_c(vec_title, " 時系列推移"),
       subtitle = str_c(format(min(data$ds), "%Y年%m月"), " ～ ", format(max(data$ds), "%Y年%m月")),
       x = "年月", y = "値") +
  theme_minimal(base_family = "notosans") +
  theme(plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "gray40"),
        panel.grid.minor = element_blank())
g_data_ts
ggsave(str_c(vec_title, "_data_timeseries.pdf"), plot = g_data_ts, width = 12, height = 6)

ts_data <- ts(data$y, start = c(year(start_ymd), month(start_ymd)), frequency = 12)

data_to_mar <- data |> filter(ds <= ymd(str_c(target_fy, "-03-01")))
ts_data_mar <- ts(data_to_mar$y, start = c(year(start_ymd), month(start_ymd)), frequency = 12)

df_actual_fy <- data |> filter(ds >= ymd(str_c(target_fy, "-04-01")) & ds <= ym(end_ym))

fy_months <- seq(from = ym(str_c(target_fy, "04")), 
                 to = ym(str_c(target_fy + 1, "03")), by = "month")

# ============================================
# 4. ヘルパー関数
# ============================================

get_fc_interval_col <- function(fc, side = c("lower", "upper"), target_pct = "80%") {
  side <- match.arg(side)
  mat <- if (!is.null(fc[[side]])) as.matrix(fc[[side]]) else NULL
  n <- if (!is.null(fc$mean)) length(fc$mean) else if (!is.null(mat)) nrow(mat) else 0
  if (is.null(mat) || n == 0) return(rep(NA_real_, n))
  cn <- colnames(mat)
  if (!is.null(cn) && target_pct %in% cn) as.numeric(mat[, target_pct])
  else if (!is.null(cn) && any(grepl(gsub("%", "", target_pct), cn))) 
    as.numeric(mat[, which(grepl(gsub("%", "", target_pct), cn))[1]])
  else as.numeric(mat[, 1])
}

get_prediction_intervals <- function(fc, h) {
  pred_value <- as.numeric(tail(fc$mean, 1))
  if (is.null(fc$lower) || is.null(fc$upper)) 
    return(list(value = pred_value, Lo_80 = NA_real_, Hi_80 = NA_real_, Lo_95 = NA_real_, Hi_95 = NA_real_))
  if (is.null(dim(fc$lower))) {
    Lo_80 <- fc$lower[1]; Hi_80 <- fc$upper[1]; Lo_95 <- fc$lower[2]; Hi_95 <- fc$upper[2]
  } else {
    Lo_80 <- as.numeric(tail(fc$lower[, "80%"], 1)); Hi_80 <- as.numeric(tail(fc$upper[, "80%"], 1))
    Lo_95 <- as.numeric(tail(fc$lower[, "95%"], 1)); Hi_95 <- as.numeric(tail(fc$upper[, "95%"], 1))
  }
  list(value = pred_value, Lo_80 = Lo_80, Hi_80 = Hi_80, Lo_95 = Lo_95, Hi_95 = Hi_95)
}

calc_metrics <- function(actual, predicted) {
  errors <- predicted - actual
  tibble(RMSE = sqrt(mean(errors^2)), MAE = mean(abs(errors)), MAPE = mean(abs(errors / actual)) * 100)
}

# ============================================
# 5. 手動ハイブリッド関数（Prophet含む）
# ============================================

#' TBATS-Prophet ハイブリッド予測（静的予測用）
#' @param data_prophet Prophet形式のデータフレーム（ds, y列）
#' @param ts_data ts形式の時系列データ
#' @param h 予測期間
#' @param weights 各モデルの重み（デフォルト: 等重み）
#' @return 予測結果のリスト
hybrid_tbats_prophet_static <- function(data_prophet, ts_data, h, weights = c(0.5, 0.5)) {
  # TBATS予測
  model_tbats <- tbats(ts_data)
  fc_tbats <- forecast(model_tbats, h = h)
  
  # Prophet予測
  suppressMessages({
    m_prophet <- prophet(data_prophet, yearly.seasonality = TRUE,
                         weekly.seasonality = FALSE, daily.seasonality = FALSE)
  })
  future_dates <- seq(from = max(data_prophet$ds) %m+% months(1), 
                      by = "month", length.out = h)
  future <- data.frame(ds = c(data_prophet$ds, future_dates))
  fc_prophet <- predict(m_prophet, future) |> 
    mutate(ds = as.Date(ds)) |>
    filter(ds %in% future_dates)
  
  # 加重平均でハイブリッド
  hybrid_mean <- weights[1] * as.numeric(fc_tbats$mean) + 
                 weights[2] * fc_prophet$yhat
  
  list(
    mean = hybrid_mean,
    tbats = as.numeric(fc_tbats$mean),
    prophet = fc_prophet$yhat,
    dates = future_dates
  )
}

#' TBATS-Prophet ハイブリッド予測（ローリング予測用）
#' @param data Prophet形式の全データ
#' @param target_month 予測対象月
#' @param start_ym 時系列の開始年月（YYYYMM形式）
#' @param weights 各モデルの重み（デフォルト: 等重み）
#' @return tibble形式の予測結果
rolling_hybrid_tbats_prophet <- function(data, target_month, start_ym, weights = c(0.5, 0.5)) {
  data_end <- min(target_month %m-% months(1), max(data$ds))
  data_filtered <- data |> filter(ds <= data_end)
  
  # ts形式に変換
  ts_data <- ts(data_filtered$y, 
                start = c(year(ym(start_ym)), month(ym(start_ym))), 
                frequency = 12)
  
  h <- interval(data_end, target_month) %/% months(1)
  
  # TBATS予測
  fc_tbats <- forecast(tbats(ts_data), h = h)
  tbats_pred <- as.numeric(tail(fc_tbats$mean, 1))
  

  # Prophet予測
  suppressMessages({
    m_prophet <- prophet(data_filtered, yearly.seasonality = TRUE,
                         weekly.seasonality = FALSE, daily.seasonality = FALSE)
  })
  future_dates <- seq(from = data_end %m+% months(1), to = target_month, by = "month")
  future <- data.frame(ds = c(data_filtered$ds, future_dates))
  fc_prophet <- predict(m_prophet, future) |> 
    mutate(ds = as.Date(ds)) |>
    filter(ds == target_month)
  prophet_pred <- fc_prophet$yhat
  
  # 加重平均
  hybrid_pred <- weights[1] * tbats_pred + weights[2] * prophet_pred
  
  tibble(ds = target_month, y = hybrid_pred)
}

tic()
# ============================================
# PART A: 静的予測（全17モデル）
# ============================================

cat("========================================\n")
cat("PART A: 静的予測（5単一 + 12ハイブリッド）\n")
cat("========================================\n")

forecast_dates <- seq(as.Date(paste0(target_fy, "-04-01")), by = "month", length.out = 12)

# --- 5単一モデル ---
cat("SARIMA...\n")
model_sarima_mar <- auto.arima(ts_data_mar)
fc_sarima_fy <- forecast(model_sarima_mar, h = 12)

cat("ETS...\n")
model_ets_mar <- ets(ts_data_mar)
fc_ets_fy <- forecast(model_ets_mar, h = 12)

cat("TBATS...\n")
model_tbats_mar <- tbats(ts_data_mar)
fc_tbats_fy <- forecast(model_tbats_mar, h = 12)

cat("NNAR...\n")
set.seed(seed_num)
model_nnar_mar <- nnetar(ts_data_mar)
fc_nnar_fy <- forecast(model_nnar_mar, h = 12, PI = TRUE, npaths = 1000)

cat("Prophet...\n")
data_prophet_mar <- data |> filter(ds < ym(str_c(target_fy, "04")))
m_prophet_mar <- prophet(data_prophet_mar, yearly.seasonality = TRUE, 
                         weekly.seasonality = FALSE, daily.seasonality = FALSE)
future_dates_fy <- seq(from = ym(str_c(target_fy, "04")), to = ym(str_c(target_fy + 1, "03")), by = "month")
future_fy <- data.frame(ds = c(data_prophet_mar$ds, future_dates_fy))
fc_prophet_fy <- predict(m_prophet_mar, future_fy) |> 
  mutate(ds = as.Date(ds)) |> filter(ds %in% future_dates_fy)

# --- TBATSなしハイブリッドモデル（4種）---
cat("ARIMA-ETS...\n")
hybrid_ae <- hybridModel(ts_data_mar, models = "ae", weights = "equal")
fc_hybrid_ae <- forecast(hybrid_ae, h = 12)

cat("ARIMA-NNAR...\n")
set.seed(seed_num)
hybrid_an <- hybridModel(ts_data_mar, models = "an", weights = "equal")
fc_hybrid_an <- forecast(hybrid_an, h = 12)

cat("ETS-NNAR...\n")
set.seed(seed_num)
hybrid_en <- hybridModel(ts_data_mar, models = "en", weights = "equal")
fc_hybrid_en <- forecast(hybrid_en, h = 12)

cat("ARIMA-ETS-NNAR...\n")
set.seed(seed_num)
hybrid_aen <- hybridModel(ts_data_mar, models = "aen", weights = "equal")
fc_hybrid_aen <- forecast(hybrid_aen, h = 12)

# --- TBATS含むハイブリッドモデル（7種）---
cat("ARIMA-TBATS...\n")
hybrid_at <- hybridModel(ts_data_mar, models = "at", weights = "equal")
fc_hybrid_at <- forecast(hybrid_at, h = 12)

cat("ETS-TBATS...\n")
hybrid_et <- hybridModel(ts_data_mar, models = "et", weights = "equal")
fc_hybrid_et <- forecast(hybrid_et, h = 12)

cat("NNAR-TBATS...\n")
set.seed(seed_num)
hybrid_nt <- hybridModel(ts_data_mar, models = "nt", weights = "equal")
fc_hybrid_nt <- forecast(hybrid_nt, h = 12)

cat("ARIMA-ETS-TBATS...\n")
hybrid_aet <- hybridModel(ts_data_mar, models = "aet", weights = "equal")
fc_hybrid_aet <- forecast(hybrid_aet, h = 12)

cat("ARIMA-NNAR-TBATS...\n")
set.seed(seed_num)
hybrid_ant <- hybridModel(ts_data_mar, models = "ant", weights = "equal")
fc_hybrid_ant <- forecast(hybrid_ant, h = 12)

cat("ETS-NNAR-TBATS...\n")
set.seed(seed_num)
hybrid_ent <- hybridModel(ts_data_mar, models = "ent", weights = "equal")
fc_hybrid_ent <- forecast(hybrid_ent, h = 12)

cat("ARIMA-ETS-NNAR-TBATS...\n")
set.seed(seed_num)
hybrid_aent <- hybridModel(ts_data_mar, models = "aent", weights = "equal")
fc_hybrid_aent <- forecast(hybrid_aent, h = 12)

# --- Prophet含むハイブリッドモデル（手動実装）---
cat("TBATS-Prophet（手動ハイブリッド）...\n")
fc_hybrid_tp <- hybrid_tbats_prophet_static(data_prophet_mar, ts_data_mar, h = 12)

# --- 静的予測データフレーム作成 ---
df_all_models_static <- bind_rows(
  # 単一モデル
  tibble(ds = forecast_dates, y = as.numeric(fc_sarima_fy$mean), Model = "SARIMA"),
  tibble(ds = forecast_dates, y = as.numeric(fc_ets_fy$mean), Model = "ETS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_tbats_fy$mean), Model = "TBATS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_nnar_fy$mean), Model = "NNAR"),
  tibble(ds = forecast_dates, y = fc_prophet_fy$yhat, Model = "Prophet"),
  # TBATSなしハイブリッド
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_ae$mean), Model = "ARIMA-ETS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_an$mean), Model = "ARIMA-NNAR"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_en$mean), Model = "ETS-NNAR"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_aen$mean), Model = "ARIMA-ETS-NNAR"),
  # TBATS含むハイブリッド
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_at$mean), Model = "ARIMA-TBATS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_et$mean), Model = "ETS-TBATS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_nt$mean), Model = "NNAR-TBATS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_aet$mean), Model = "ARIMA-ETS-TBATS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_ant$mean), Model = "ARIMA-NNAR-TBATS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_ent$mean), Model = "ETS-NNAR-TBATS"),
  tibble(ds = forecast_dates, y = as.numeric(fc_hybrid_aent$mean), Model = "ARIMA-ETS-NNAR-TBATS"),
  # Prophet含むハイブリッド（手動実装）
  tibble(ds = forecast_dates, y = fc_hybrid_tp$mean, Model = "TBATS-Prophet")
)

df_actual_for_plot <- df_actual_fy |> mutate(ds = as.Date(ds))

# --- 静的予測グラフ ---
g_all_static <- ggplot() +
  geom_line(data = df_all_models_static, aes(x = ds, y = y, color = Model), linewidth = 0.8) +
  geom_point(data = df_all_models_static, aes(x = ds, y = y, color = Model), size = 1.5) +
  geom_line(data = df_actual_for_plot, aes(x = ds, y = y, color = "実績値"), 
            linewidth = 1.2, linetype = "dashed") +
  geom_point(data = df_actual_for_plot, aes(x = ds, y = y), color = "black", size = 2.5) +
  scale_color_manual(values = model_colors, name = "モデル") +
  scale_x_date(date_breaks = "1 month", date_labels = "%Y-%m") +
  scale_y_continuous(labels = scales::comma) +
  labs(title = str_c(target_fy, "年度予測 - 全モデル比較（静的予測）"),
       subtitle = "5単一モデル + 12ハイブリッドモデル（TBATS-Prophet含む）", x = "年月", y = "値") +
  theme_minimal(base_family = "notosans") +
  theme(plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "gray40"),
        legend.position = "bottom", panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = guide_legend(nrow = 3))

ggsave(str_c(vec_title, "_forecast_all_models_static.pdf"), plot = g_all_static, width = 14, height = 8)

# ============================================
# PART B: ローリング予測（全17モデル）
# ============================================

cat("\n========================================\n")
cat("PART B: ローリング予測（5単一 + 12ハイブリッド）\n")
cat("========================================\n")

df_actual_rolling <- data |> 
  filter(ds >= ym(str_c(target_fy, "04")) & ds <= ym(str_c(target_fy + 1, "03"))) |>
  rename(actual = y)

# ローリング予測関数群（単一モデル）
rolling_sarima <- function(data, target_month, start_ym) {
  data_end <- min(target_month %m-% months(1), max(data$ds))
  data_filtered <- data |> filter(ds <= data_end)
  ts <- ts(data_filtered$y, start = c(year(ym(start_ym)), month(ym(start_ym))), frequency = 12)
  h <- interval(data_end, target_month) %/% months(1)
  fc <- forecast(auto.arima(ts), h = h)
  tibble(ds = target_month, y = as.numeric(tail(fc$mean, 1)))
}

rolling_ets <- function(data, target_month, start_ym) {
  data_end <- min(target_month %m-% months(1), max(data$ds))
  data_filtered <- data |> filter(ds <= data_end)
  ts <- ts(data_filtered$y, start = c(year(ym(start_ym)), month(ym(start_ym))), frequency = 12)
  h <- interval(data_end, target_month) %/% months(1)
  fc <- forecast(ets(ts), h = h)
  tibble(ds = target_month, y = as.numeric(tail(fc$mean, 1)))
}

rolling_tbats <- function(data, target_month, start_ym) {
  data_end <- min(target_month %m-% months(1), max(data$ds))
  data_filtered <- data |> filter(ds <= data_end)
  ts <- ts(data_filtered$y, start = c(year(ym(start_ym)), month(ym(start_ym))), frequency = 12)
  h <- interval(data_end, target_month) %/% months(1)
  fc <- forecast(tbats(ts), h = h)
  tibble(ds = target_month, y = as.numeric(tail(fc$mean, 1)))
}

rolling_nnar <- function(data, target_month, start_ym, seed = seed_num) {
  data_end <- min(target_month %m-% months(1), max(data$ds))
  data_filtered <- data |> filter(ds <= data_end)
  ts <- ts(data_filtered$y, start = c(year(ym(start_ym)), month(ym(start_ym))), frequency = 12)
  h <- interval(data_end, target_month) %/% months(1)
  set.seed(seed)
  fc <- forecast(nnetar(ts), h = h, PI = FALSE)
  tibble(ds = target_month, y = as.numeric(tail(fc$mean, 1)))
}

rolling_prophet <- function(data, target_month) {
  data_end <- min(target_month %m-% months(1), max(data$ds))
  data_filtered <- data |> filter(ds <= data_end)
  suppressMessages({ m <- prophet(data_filtered, yearly.seasonality = TRUE, 
                                   weekly.seasonality = FALSE, daily.seasonality = FALSE) })
  future_dates <- seq(from = data_end %m+% months(1), to = target_month, by = "month")
  future <- data.frame(ds = c(data_filtered$ds, future_dates))
  fc <- predict(m, future) |> mutate(ds = as.Date(ds)) |> filter(ds == target_month)
  tibble(ds = target_month, y = fc$yhat)
}

# ローリング予測関数（forecastHybridモデル）
rolling_hybrid <- function(data, target_month, start_ym, models_code, seed = seed_num) {
  data_end <- min(target_month %m-% months(1), max(data$ds))
  data_filtered <- data |> filter(ds <= data_end)
  ts <- ts(data_filtered$y, start = c(year(ym(start_ym)), month(ym(start_ym))), frequency = 12)
  h <- interval(data_end, target_month) %/% months(1)
  set.seed(seed)
  model <- hybridModel(ts, models = models_code, weights = "equal")
  fc <- forecast(model, h = h)
  tibble(ds = target_month, y = as.numeric(tail(fc$mean, 1)))
}

# --- ローリング予測実行（単一モデル）---
cat("SARIMA ローリング...\n")
df_r_sarima <- map_dfr(fy_months, ~rolling_sarima(data, .x, start_ym)) |> mutate(Model = "SARIMA")

cat("ETS ローリング...\n")
df_r_ets <- map_dfr(fy_months, ~rolling_ets(data, .x, start_ym)) |> mutate(Model = "ETS")

cat("TBATS ローリング...\n")
df_r_tbats <- map_dfr(fy_months, ~rolling_tbats(data, .x, start_ym)) |> mutate(Model = "TBATS")

cat("NNAR ローリング...\n")
df_r_nnar <- map_dfr(fy_months, ~rolling_nnar(data, .x, start_ym)) |> mutate(Model = "NNAR")

cat("Prophet ローリング...\n")
df_r_prophet <- map_dfr(fy_months, ~rolling_prophet(data, .x)) |> mutate(Model = "Prophet")

# --- ローリング予測実行（TBATSなしハイブリッド）---
cat("ARIMA-ETS ローリング...\n")
df_r_ae <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "ae")) |> mutate(Model = "ARIMA-ETS")

cat("ARIMA-NNAR ローリング...\n")
df_r_an <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "an")) |> mutate(Model = "ARIMA-NNAR")

cat("ETS-NNAR ローリング...\n")
df_r_en <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "en")) |> mutate(Model = "ETS-NNAR")

cat("ARIMA-ETS-NNAR ローリング...\n")
df_r_aen <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "aen")) |> mutate(Model = "ARIMA-ETS-NNAR")

# --- ローリング予測実行（TBATS含むハイブリッド）---
cat("ARIMA-TBATS ローリング...\n")
df_r_at <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "at")) |> mutate(Model = "ARIMA-TBATS")

cat("ETS-TBATS ローリング...\n")
df_r_et <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "et")) |> mutate(Model = "ETS-TBATS")

cat("NNAR-TBATS ローリング...\n")
df_r_nt <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "nt")) |> mutate(Model = "NNAR-TBATS")

cat("ARIMA-ETS-TBATS ローリング...\n")
df_r_aet <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "aet")) |> mutate(Model = "ARIMA-ETS-TBATS")

cat("ARIMA-NNAR-TBATS ローリング...\n")
df_r_ant <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "ant")) |> mutate(Model = "ARIMA-NNAR-TBATS")

cat("ETS-NNAR-TBATS ローリング...\n")
df_r_ent <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "ent")) |> mutate(Model = "ETS-NNAR-TBATS")

cat("ARIMA-ETS-NNAR-TBATS ローリング...\n")
df_r_aent <- map_dfr(fy_months, ~rolling_hybrid(data, .x, start_ym, "aent")) |> mutate(Model = "ARIMA-ETS-NNAR-TBATS")

# --- ローリング予測実行（Prophet含むハイブリッド・手動実装）---
cat("TBATS-Prophet ローリング（手動ハイブリッド）...\n")
df_r_tp <- map_dfr(fy_months, ~rolling_hybrid_tbats_prophet(data, .x, start_ym)) |> 
  mutate(Model = "TBATS-Prophet")

# --- ローリング予測データフレーム作成 ---
df_rolling_all <- bind_rows(
  # 単一モデル
  df_r_sarima, df_r_ets, df_r_tbats, df_r_nnar, df_r_prophet,
  # TBATSなしハイブリッド
  df_r_ae, df_r_an, df_r_en, df_r_aen,
  # TBATS含むハイブリッド
  df_r_at, df_r_et, df_r_nt, df_r_aet, df_r_ant, df_r_ent, df_r_aent,
  # Prophet含むハイブリッド（手動実装）
  df_r_tp
)

df_actual_plot_rolling <- df_actual_rolling |> filter(!is.na(actual))

# --- ローリング予測グラフ ---
g_rolling_all <- ggplot() +
  geom_line(data = df_rolling_all, aes(x = ds, y = y, color = Model), linewidth = 0.8) +
  geom_point(data = df_rolling_all, aes(x = ds, y = y, color = Model), size = 1.5) +
  geom_line(data = df_actual_plot_rolling, aes(x = ds, y = actual, color = "実績値"),
            linewidth = 1.2, linetype = "dashed") +
  geom_point(data = df_actual_plot_rolling, aes(x = ds, y = actual), color = "black", size = 2.5) +
  scale_color_manual(values = model_colors, name = "モデル") +
  scale_x_date(limits = c(ym(str_c(target_fy, "04")), ym(str_c(target_fy + 1, "03"))),
               date_breaks = "1 month", date_labels = "%Y-%m") +
  scale_y_continuous(labels = scales::comma) +
  labs(title = str_c(target_fy, "年度 ローリング予測比較：全17モデル"),
       subtitle = "5単一モデル + 12ハイブリッドモデル（TBATS-Prophet含む）", x = "年月", y = "値") +
  theme_minimal(base_family = "notosans") +
  theme(plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "gray40"),
        legend.position = "bottom", panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  guides(color = guide_legend(nrow = 3))

ggsave(str_c(vec_title, "_rolling_all_models.pdf"), plot = g_rolling_all, width = 14, height = 8)

# ============================================
# PART C: 精度計算と順位ヒートマップ
# ============================================

cat("\n========================================\n")
cat("PART C: 精度計算と順位ヒートマップ\n")
cat("========================================\n")

model_names <- c(
  # 単一モデル
  "SARIMA", "ETS", "TBATS", "NNAR", "Prophet",
  # TBATSなしハイブリッド
  "ARIMA-ETS", "ARIMA-NNAR", "ETS-NNAR", "ARIMA-ETS-NNAR",
  # TBATS含むハイブリッド
  "ARIMA-TBATS", "ETS-TBATS", "NNAR-TBATS", 
  "ARIMA-ETS-TBATS", "ARIMA-NNAR-TBATS", "ETS-NNAR-TBATS", "ARIMA-ETS-NNAR-TBATS",
  # Prophet含むハイブリッド（手動実装）
  "TBATS-Prophet"
)

# --- 静的予測の精度 ---
df_actual_comp <- df_actual_fy |> mutate(ds = as.Date(ds)) |> select(ds, actual = y)

df_static_wide <- df_all_models_static |> 
  pivot_wider(names_from = Model, values_from = y) |>
  left_join(df_actual_comp, by = "ds") |>
  filter(!is.na(actual))

metrics_static <- map_dfr(model_names, function(m) {
  calc_metrics(df_static_wide$actual, df_static_wide[[m]]) |> mutate(Model = m)
}) |> select(Model, RMSE, MAE, MAPE)

# --- ローリング予測の精度 ---
df_rolling_wide <- df_rolling_all |> 
  pivot_wider(names_from = Model, values_from = y) |>
  left_join(df_actual_rolling, by = "ds") |>
  filter(!is.na(actual))

metrics_rolling <- map_dfr(model_names, function(m) {
  calc_metrics(df_rolling_wide$actual, df_rolling_wide[[m]]) |> mutate(Model = m)
}) |> select(Model, RMSE, MAE, MAPE)

# --- 順位表作成 ---
rank_static <- metrics_static |>
  mutate(Rank_RMSE = rank(RMSE), Rank_MAE = rank(MAE), Rank_MAPE = rank(MAPE),
         Avg_Rank = (Rank_RMSE + Rank_MAE + Rank_MAPE) / 3) |>
  arrange(Avg_Rank) |> mutate(Overall_Rank = row_number())

rank_rolling <- metrics_rolling |>
  mutate(Rank_RMSE = rank(RMSE), Rank_MAE = rank(MAE), Rank_MAPE = rank(MAPE),
         Avg_Rank = (Rank_RMSE + Rank_MAE + Rank_MAPE) / 3) |>
  arrange(Avg_Rank) |> mutate(Overall_Rank = row_number())

# --- ヒートマップ用データ ---
df_rank_comparison <- bind_rows(
  rank_static |> select(Model, Rank_RMSE, Rank_MAE, Rank_MAPE, Overall_Rank) |> mutate(Method = "静的予測"),
  rank_rolling |> select(Model, Rank_RMSE, Rank_MAE, Rank_MAPE, Overall_Rank) |> mutate(Method = "ローリング予測")
) |>
  pivot_longer(cols = starts_with("Rank") | starts_with("Overall"),
               names_to = "Metric", values_to = "Rank") |>
  mutate(
    Metric = case_when(
      Metric == "Rank_RMSE" ~ "RMSE順位",
      Metric == "Rank_MAE" ~ "MAE順位",
      Metric == "Rank_MAPE" ~ "MAPE順位",
      Metric == "Overall_Rank" ~ "総合順位"
    ),
    Metric = factor(Metric, levels = c("RMSE順位", "MAE順位", "MAPE順位", "総合順位")),
    Model = factor(Model, levels = model_names),
    Method = factor(Method, levels = c("静的予測", "ローリング予測"))
  )

# --- 順位ヒートマップ ---
g_rank_heatmap <- ggplot(df_rank_comparison, aes(x = Metric, y = Model, fill = Rank)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = Rank), size = 3, fontface = "bold") +
  scale_fill_gradient(low = "#4DAF4A", high = "#E41A1C", breaks = 1:17, limits = c(1, 17)) +
  facet_wrap(~ Method) +
  labs(title = str_c(vec_title, ": モデル順位比較（全17モデル）"),
       subtitle = "緑=1位（最良）、赤=17位（最下位）",
       x = "", y = "", fill = "順位") +
  theme_minimal(base_family = "notosans") +
  theme(plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "gray40"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 9),
        strip.text = element_text(size = 12, face = "bold"))

ggsave(str_c(vec_title, "_rank_heatmap.pdf"), plot = g_rank_heatmap, width = 14, height = 10)

# ============================================
# データフレーム出力
# ============================================

cat("\n========================================\n")
cat("データフレーム出力\n")
cat("========================================\n")

write_excel_csv(df_all_models_static |> mutate(across(where(is.numeric), ~ round(., 1))),
                str_c(vec_title, "_static_all_models.csv"))

write_excel_csv(df_rolling_all |> mutate(across(where(is.numeric), ~ round(., 1))),
                str_c(vec_title, "_rolling_all_models.csv"))

write_excel_csv(df_rank_comparison, str_c(vec_title, "_rank_comparison.csv"))

# 精度サマリーも出力
write_excel_csv(rank_static |> mutate(across(where(is.numeric), ~ round(., 2))),
                str_c(vec_title, "_metrics_static.csv"))

write_excel_csv(rank_rolling |> mutate(across(where(is.numeric), ~ round(., 2))),
                str_c(vec_title, "_metrics_rolling.csv"))

cat("\n出力完了:\n")
cat("  - ", str_c(vec_title, "_data_timeseries.pdf"), "\n")
cat("  - ", str_c(vec_title, "_forecast_all_models_static.pdf"), "\n")
cat("  - ", str_c(vec_title, "_rolling_all_models.pdf"), "\n")
cat("  - ", str_c(vec_title, "_rank_heatmap.pdf"), "\n")
cat("  - ", str_c(vec_title, "_static_all_models.csv"), "\n")
cat("  - ", str_c(vec_title, "_rolling_all_models.csv"), "\n")
cat("  - ", str_c(vec_title, "_rank_comparison.csv"), "\n")
cat("  - ", str_c(vec_title, "_metrics_static.csv"), "\n")
cat("  - ", str_c(vec_title, "_metrics_rolling.csv"), "\n")

cat("\n========================================\n")
cat("モデル構成サマリー\n")
cat("========================================\n")
cat("単一モデル (5種):\n")
cat("  SARIMA, ETS, TBATS, NNAR, Prophet\n")
cat("\nTBATSなしハイブリッド (4種) [forecastHybrid]:\n")
cat("  ARIMA-ETS, ARIMA-NNAR, ETS-NNAR, ARIMA-ETS-NNAR\n")
cat("\nTBATS含むハイブリッド (7種) [forecastHybrid]:\n")
cat("  ARIMA-TBATS, ETS-TBATS, NNAR-TBATS,\n")
cat("  ARIMA-ETS-TBATS, ARIMA-NNAR-TBATS, ETS-NNAR-TBATS,\n")
cat("  ARIMA-ETS-NNAR-TBATS\n")
cat("\nProphet含むハイブリッド (1種) [手動実装]:\n")
cat("  TBATS-Prophet\n")
cat("\n合計: 17モデル\n")

toc()