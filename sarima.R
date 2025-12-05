rm(list = ls())
library(conflicted)
library(tidyverse)
library(forecast)
library(tseries)
library(showtext)
conflicts_prefer(dplyr::filter)
# Google Fontsから日本語フォントを追加
font_add_google("Noto Sans JP", "notosans")
showtext_auto()

target_fy <- 2025  # 予測対象年度（2025年度）
vec_title <- c("売上")

# csvファイルの読み込み（ファイル名を指定）
file_path <- c("income.csv")  # ファイルパスを調整
data <- read_csv(file_path) |> 
  mutate(ym = ymd(ym))
start_ymd <- slice(data, 1) |> pull(ym)
end_ymd <- slice(data, nrow(data)) |> pull(ym)
start_ym <- year(start_ymd) * 100 + month(start_ymd)
end_ym <- year(end_ymd) * 100 + month(end_ymd)
ts_data <- ts(data$value,
              start = c(year(start_ymd), month(start_ymd)),
              frequency = 12)
# データのプロット（視覚確認）
plot(ts_data, main = str_c("Monthly Value (", start_ym, " - ", end_ym, ")"),
     ylab = "Value", xlab = "YM")

model <- auto.arima(ts_data)
# モデル概要表示
summary(model)

# ============================================
# モデル名を自動取得する関数
# ============================================
get_arima_model_name <- function(model, simplified = TRUE) {
  order <- arimaorder(model)
  p <- order["p"]
  d <- order["d"]
  q <- order["q"]
  P <- order["P"]
  D <- order["D"]
  Q <- order["Q"]
  freq <- order["Frequency"]
  
  # ドリフト項の有無を確認
  has_drift <- "drift" %in% names(coef(model))
  
  # 季節成分の有無

  has_seasonal <- !(P == 0 && D == 0 && Q == 0)
  
  if (simplified) {
    # 簡略化した名前で表示
    if (has_seasonal) {
      # 季節モデル → 常にSARIMA表記
      model_name <- sprintf("SARIMA(%d,%d,%d)(%d,%d,%d)[%d]", 
                            p, d, q, P, D, Q, freq)
    } else if (d == 0 && p > 0 && q == 0) {
      # AR(p)モデル
      model_name <- sprintf("AR(%d)", p)
    } else if (d == 0 && p == 0 && q > 0) {
      # MA(q)モデル
      model_name <- sprintf("MA(%d)", q)
    } else if (d == 0 && p > 0 && q > 0) {
      # ARMA(p,q)モデル
      model_name <- sprintf("ARMA(%d,%d)", p, q)
    } else {
      # ARIMA(p,d,q)モデル
      model_name <- sprintf("ARIMA(%d,%d,%d)", p, d, q)
    }
  } else {
    # 常にARIMA/SARIMA形式で表示
    if (has_seasonal) {
      model_name <- sprintf("ARIMA(%d,%d,%d)(%d,%d,%d)[%d]", 
                            p, d, q, P, D, Q, freq)
    } else {
      model_name <- sprintf("ARIMA(%d,%d,%d)", p, d, q)
    }
  }
  
  # ドリフト項がある場合は追記
  if (has_drift) {
    model_name <- paste0(model_name, " with drift")
  }
  
  return(model_name)
}
model_name <- get_arima_model_name(model, simplified = TRUE)
print(paste("選択されたモデル:", model_name))

fc <- forecast(model, h = 12)  
plot(fc)

df_fc <- dplyr::tibble(
  ym = seq(from = ym(end_ym) + months(1), by = "month", length.out = 12),
  value = fc$mean,
  Lo_80 = fc$lower[, "80%"],
  Hi_80 = fc$upper[, "80%"],
  Lo_95 = fc$lower[, "95%"],
  Hi_95 = fc$upper[, "95%"],
  Type = "Forecast")
df_historical <- data |> 
  mutate(Type = "Historical")

df_forecast <- df_fc |> 
  select(ym, value, Lo_80, Hi_80, Lo_95, Hi_95, Type)

g1 <- ggplot() +
  # 95% prediction interval (wider, lighter)
  geom_ribbon(data = df_forecast,
              aes(x = ym, ymin = Lo_95, ymax = Hi_95),
              fill = "steelblue", alpha = 0.2) +
  # 80% prediction interval (narrower, slightly darker)
  geom_ribbon(data = df_forecast,
              aes(x = ym, ymin = Lo_80, ymax = Hi_80),
              fill = "steelblue", alpha = 0.3) +
  # Historical data line
  geom_line(data = df_historical,
            aes(x = ym, y = value, color = "実績値"),
            linewidth = 0.8) +
  # Forecast line
  geom_line(data = df_forecast,
            aes(x = ym, y = value, color = "予測値"),
            linewidth = 0.8) +
  # Point at connection
  geom_point(data = df_forecast,
             aes(x = ym, y = value),
             color = "tomato", size = 1.5) +
  # Styling
  scale_color_manual(values = c("実績値" = "black", "予測値" = "tomato"),
                     name = "") +
  scale_x_datetime(date_breaks = "1 year", date_labels = "%Y") +
  scale_y_continuous(labels = scales::comma) +
  labs(title = str_c(vec_title, "の時系列予測 (", start_ym, " - ", end_ym + 100, ")"),
       subtitle = str_c(model_name, "モデルによる予測、80%・95%予測区間付き"),
       x = "年月",
       y = "値") +
  theme_minimal(base_family = "notosans") +
  theme(
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 10, color = "gray40"),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )
g1
ggsave(str_c(vec_title,"_forecast_timeseries_full.pdf"),
       plot = g1, width = 12, height = 6)
