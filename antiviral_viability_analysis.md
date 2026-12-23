細胞存活率、抗病毒抑制率與時間序列雙因子分析
================

- [1. 研究目的](#1-研究目的)
- [2. 分析流程](#2-分析流程)
- [3. 示範資料](#3-示範資料)
- [4. R 程式碼與執行結果](#4-r-程式碼與執行結果)
- [5. 預期輸出](#5-預期輸出)

## 1. 研究目的

本分析示範如何使用 R
語言進行細胞存活率、抗病毒抑制率與時間序列雙因子變異數分析（Two-way
ANOVA），並自動產生統計摘要與視覺化圖表。

**主要目的**：評估藥物在不同濃度下的細胞毒性（CC50）、抗病毒抑制效果（EC50）與選擇性指數（SI
= CC50 /
EC50），並比較不同給藥時機（Time-of-Addition）在各時間點的反應差異。

## 2. 分析流程

1.  載入 R 套件（`ggplot2`）與建立模擬實驗數據。
2.  建立半數濃度估算函式（`estimate_half_max`，優先使用
    `drc::LL.4`，未安裝時自動改用 `nls`）。
3.  計算細胞存活率、CC50、抗病毒抑制率、EC50 與選擇性指數（SI）。
4.  繪製細胞存活率與抗病毒抑制率雙曲線對照圖。
5.  進行多組處理 × 不同時間點之雙因子變異數分析（Two-way
    ANOVA）並繪製折線圖。

## 3. 示範資料

本分析以程式內部模擬資料（`set.seed(123)`）產生兩組實驗表格，無需外部檔案即可重現。下表整理實驗設計結構：

| 分析單元 | 分組與條件 | 重複數 | 主要指標 / 方法 |
|:---|:---|:---|:---|
| **Part 1：細胞毒性評估** | 8 個濃度梯度：`0, 0.3125, 0.625, 1.25, 2.5, 5, 10, 20 mg/mL` | n = 3（24 筆） | 相對存活率（%），估算 CC50 |
| **Part 2：抗病毒抑制率** | 8 個濃度梯度：`0, 0.3125, 0.625, 1.25, 2.5, 5, 10, 20 mg/mL` | n = 3（24 筆） | 病毒抑制率（%），估算 EC50 與 SI |
| **Part 3：時間序列分析** | 4 組處理 × 4 時間點（`0h, 2h, 6h, 12h`） | n = 3（48 筆） | Two-way ANOVA (`aov(response ~ treatment * time)`) |

## 4. R 程式碼與執行結果

以下為完整的分析程式碼，執行後將自動輸出統計摘要與兩張核心視覺化圖表：

``` r
# ==============================================================================
# 主題整合：
#   1. 細胞存活率濃度梯度分析與 CC50 估算
#   2. 藥物抗病毒抑制率、EC50 與選擇性指數（SI = CC50 / EC50）計算
#   3. 多組處理 × 不同時間點（Time-of-Addition / 時間序列）雙因子變異數分析
# ==============================================================================

library(ggplot2)
has_drc <- requireNamespace("drc", quietly = TRUE)

# 輔助函式：估算半數有效/毒性濃度（CC50 或 EC50）
estimate_half_max <- function(conc_vec, resp_vec, start_val = 5) {
  df_pos <- data.frame(conc = conc_vec, resp = resp_vec)
  df_pos <- subset(df_pos, conc > 0)
  
  if (has_drc) {
    fit <- tryCatch(
      drc::drm(
        resp ~ conc,
        data = df_pos,
        fct = drc::LL.4(names = c("Slope", "Lower", "Upper", "ED50"))
      ),
      error = function(e) NULL
    )
    if (!is.null(fit)) {
      return(as.numeric(coef(fit)["ED50:(Intercept)"]))
    }
  }
  
  fit_nls <- nls(
    resp ~ 100 / (1 + (conc / half_val)^hill),
    data = df_pos,
    start = list(half_val = start_val, hill = 2)
  )
  return(as.numeric(coef(fit_nls)["half_val"]))
}

# ------------------------------------------------------------------------------
# Part 1 & Part 2：細胞存活率（CC50）、抗病毒抑制率（EC50）與 SI 計算
# ------------------------------------------------------------------------------
set.seed(123)
concentrations <- c(0, 0.3125, 0.625, 1.25, 2.5, 5, 10, 20)
n_rep <- 3

# 1A. 模擬細胞存活率數據（計算 CC50）
viab_df <- expand.grid(rep = paste0("Rep", seq_len(n_rep)), conc = concentrations)
true_viab <- 100 / (1 + (viab_df$conc / 6.5)^2.2)
ctrl_signal <- 1.00
viab_df$signal <- (true_viab / 100) * ctrl_signal + rnorm(nrow(viab_df), 0, 0.03)
viab_df$viability_pct <- (viab_df$signal / mean(viab_df$signal[viab_df$conc == 0])) * 100

cc50_est <- estimate_half_max(viab_df$conc, viab_df$viability_pct, start_val = 6)

# 1B. 模擬抗病毒抑制率數據（計算 EC50）
inh_df <- expand.grid(rep = paste0("Rep", seq_len(n_rep)), conc = concentrations)
true_inh <- ifelse(inh_df$conc == 0, 0, 100 / (1 + (1.2 / inh_df$conc)^1.8))
inh_df$inhibition_pct <- pmin(pmax(true_inh + rnorm(nrow(inh_df), 0, 4), 0), 100)

ec50_est <- estimate_half_max(inh_df$conc, inh_df$inhibition_pct, start_val = 1.5)
si_est <- cc50_est / ec50_est

cat("=== Part 1 & 2：毒性與抗病毒指標摘要 ===\n")
```

    ## === Part 1 & 2：毒性與抗病毒指標摘要 ===

``` r
cat(sprintf("CC50 估算值：%.2f mg/mL\n", cc50_est))
```

    ## CC50 估算值：6.38 mg/mL

``` r
cat(sprintf("EC50 估算值：%.2f mg/mL\n", ec50_est))
```

    ## EC50 估算值：1.15 mg/mL

``` r
cat(sprintf("選擇性指數（SI = CC50 / EC50）：%.2f\n\n", si_est))
```

    ## 選擇性指數（SI = CC50 / EC50）：5.54

``` r
# 彙整兩項指標的平均與 SD 並合併作圖
sum_viab <- aggregate(viability_pct ~ conc, data = viab_df, FUN = function(x) c(mean = mean(x), sd = sd(x)))
sum_inh  <- aggregate(inhibition_pct ~ conc, data = inh_df,  FUN = function(x) c(mean = mean(x), sd = sd(x)))

curve_df <- rbind(
  data.frame(
    conc = sum_viab$conc,
    metric = "Cell Viability (%)",
    mean_val = sum_viab$viability_pct[, "mean"],
    sd_val = sum_viab$viability_pct[, "sd"]
  ),
  data.frame(
    conc = sum_inh$conc,
    metric = "Antiviral Inhibition (%)",
    mean_val = sum_inh$inhibition_pct[, "mean"],
    sd_val = sum_inh$inhibition_pct[, "sd"]
  )
)
curve_df$conc_plot <- ifelse(curve_df$conc == 0, 0.1, curve_df$conc)

p_curves <- ggplot(curve_df, aes(x = conc_plot, y = mean_val, color = metric, group = metric)) +
  geom_hline(yintercept = 50, linetype = "dashed", color = "gray50") +
  geom_errorbar(aes(ymin = mean_val - sd_val, ymax = mean_val + sd_val), width = 0.08) +
  geom_point(size = 2.6) +
  geom_line(linewidth = 0.9) +
  scale_x_log10(
    breaks = c(0.1, 0.3125, 0.625, 1.25, 2.5, 5, 10, 20),
    labels = c("0\n(Ctrl)", "0.3125", "0.625", "1.25", "2.5", "5", "10", "20")
  ) +
  scale_color_manual(values = c(
    "Cell Viability (%)" = "#2B5C8F",
    "Antiviral Inhibition (%)" = "#C0392B"
  )) +
  ylim(-5, 120) +
  labs(
    title = "Cell Viability vs. Antiviral Inhibition Dose-Response",
    subtitle = sprintf("CC50 = %.2f mg/mL | EC50 = %.2f mg/mL | SI = %.2f", cc50_est, ec50_est, si_est),
    x = "Concentration (mg/mL)",
    y = "Percentage (%)",
    color = "Assay Metric"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

print(p_curves)
```

![](antiviral_viability_analysis_files/figure-gfm/antiviral_viability_analysis-1.png)<!-- -->

``` r
# ------------------------------------------------------------------------------
# Part 3：多組處理 × 不同時間點（Time-of-Addition / 時間序列）雙因子分析
# ------------------------------------------------------------------------------
time_points <- factor(c("0h", "2h", "6h", "12h"), levels = c("0h", "2h", "6h", "12h"))
treatments  <- factor(
  c("Virus Control", "Pretreatment (-2h)", "Co-treatment (0h)", "Post-treatment (+2h)"),
  levels = c("Virus Control", "Pretreatment (-2h)", "Co-treatment (0h)", "Post-treatment (+2h)")
)

ts_df <- expand.grid(treatment = treatments, time = time_points, rep = seq_len(n_rep))

ts_df$response <- mapply(function(tr, tm) {
  tr_str <- as.character(tr)
  tm_str <- as.character(tm)
  base_val <- if (tr_str == "Virus Control") {
    0
  } else if (tr_str == "Pretreatment (-2h)") {
    switch(tm_str, "0h" = 5, "2h" = 22, "6h" = 35, "12h" = 38, 0)
  } else if (tr_str == "Co-treatment (0h)") {
    switch(tm_str, "0h" = 10, "2h" = 58, "6h" = 78, "12h" = 82, 0)
  } else if (tr_str == "Post-treatment (+2h)") {
    switch(tm_str, "0h" = 0, "2h" = 18, "6h" = 52, "12h" = 68, 0)
  } else {
    0
  }
  base_val + rnorm(1, mean = 0, sd = 5)
}, ts_df$treatment, ts_df$time)

ts_df$response <- pmin(pmax(ts_df$response, 0), 100)

anova_fit <- aov(response ~ treatment * time, data = ts_df)

cat("\n=== Part 3：雙因子變異數分析（Two-way ANOVA）結果 ===\n")
```

    ## 
    ## === Part 3：雙因子變異數分析（Two-way ANOVA）結果 ===

``` r
print(summary(anova_fit))
```

    ##                Df Sum Sq Mean Sq F value Pr(>F)    
    ## treatment       3  19645    6548  442.58 <2e-16 ***
    ## time            3  12922    4307  291.12 <2e-16 ***
    ## treatment:time  9   7178     798   53.91 <2e-16 ***
    ## Residuals      32    473      15                   
    ## ---
    ## Signif. codes:  
    ## 0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

``` r
ts_summary <- aggregate(
  response ~ treatment + time,
  data = ts_df,
  FUN = function(x) c(mean = mean(x), sd = sd(x))
)
ts_plot_df <- data.frame(
  treatment = ts_summary$treatment,
  time = ts_summary$time,
  mean_resp = ts_summary$response[, "mean"],
  sd_resp = ts_summary$response[, "sd"]
)

p_time <- ggplot(ts_plot_df, aes(x = time, y = mean_resp, color = treatment, group = treatment)) +
  geom_errorbar(aes(ymin = mean_resp - sd_resp, ymax = mean_resp + sd_resp), width = 0.12) +
  geom_point(size = 2.8) +
  geom_line(linewidth = 0.9) +
  ylim(-5, 110) +
  labs(
    title = "Time-of-Addition / Time-Course Response Across Groups",
    subtitle = "Two-way ANOVA: Treatment × Time Interaction",
    x = "Time Point",
    y = "Inhibition / Response (%)",
    color = "Treatment Group"
  ) +
  theme_bw(base_size = 12) +
  theme(plot.title = element_text(face = "bold"), panel.grid.minor = element_blank())

print(p_time)
```

![](antiviral_viability_analysis_files/figure-gfm/antiviral_viability_analysis-2.png)<!-- -->

## 5. 預期輸出

當 R Markdown 成功編譯（Knit）後，報告中會呈現以下內容：

- 一張比較細胞存活率與抗病毒抑制率的劑量反應雙曲線圖，副標題顯示
  `CC50 = 6.38 mg/mL | EC50 = 1.15 mg/mL | SI = 5.54`。
- 一張比較四個處理組別在 `0h`、`2h`、`6h`、`12h`
  反應變化的時間序列分組折線圖（含 SD 誤差線）。
- Console 輸出的 CC50、EC50、SI 計算摘要與 Two-way ANOVA 變異數分析表。
- 完整的程式碼執行結果與必要的文字說明。
