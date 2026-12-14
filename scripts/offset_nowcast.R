#####This is a script for the offset model

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(mgcv)
library(lubridate)
library(MASS)

# ============================================================
# 1. PARAMETERS
# ============================================================

country_name <- "Somalia"
data <- readRDS("base_df.rds")
data <- filter(data, country == country_name)

###MAXIMUM DELAY BASED ON DIFFERENT COUNTRY
D <- 6

#The start of the rolling window
##choose a tuesday

T_start <- as.Date("2026-04-14")
T_start <- floor_date(T_start, unit = "week", week_start = 1)
###Number of rolling window
N <- 10
T_end <- T_start + N

##Window for delay estimation
W <- 20

##Nowcast window
NW <- D

###STore comparison

comparison_data <- data.frame(n = numeric(), 
                              true_n = numeric(), 
                              nowcast_rho = numeric(),
                              rho = numeric(),
                              date = numeric())

pdf("all_plots.pdf", width = 10, height = 6)

###store rho

rho_vec <- c()

for (i in 1:N){
  
  print(i)
  T <- T_start + (i-1)*7 ###the download date
  set.seed(123)
  
  # ============================================================
  # 2. PREPARE DATA
  # ============================================================
  
  # Define weekly intervals relative to T
  
  all_events <- data %>%
    mutate(
      event_date = as.Date(event_date),
      timestamp_date = as.Date(timestamp_date),
      event_type = as.character(event_type),
      country = as.character(country)
    ) %>%
    arrange(timestamp_date) %>%
    mutate(
      occurence_week = floor_date(event_date, unit = "week", week_start = 1),
      report_week = floor_date(timestamp_date, unit = "week", week_start = 1),
      delay_week = as.integer(
        (report_week - occurence_week) / 7
      )
    ) %>%
    filter(delay_week <= D)
  
  # Reconstruct vintage T
  
  df <- all_events %>%
    filter(
      timestamp_date <= T,
    )
  
  
  # ============================================================
  # 3. REPORTING DELAY DISTRIBUTION
  # ============================================================
  
  # Mature occurrence cohorts
  
  mature <- df %>%
    filter(occurence_week <= T-D*7 & occurence_week >= T-(D+W-1)*7) 
  
  
  x <- mature$delay_week
  x <- x[!is.na(x)]
  
  risk_data <- tibble(
    delay_week = 0:D,
    hits = vapply(0:D, function(d) sum(x == d), integer(1)),
    risk = vapply(0:D, function(d) sum(x >= d), integer(1))
  ) %>%
    filter(risk > 0)
  
  # Pool event types with fewer than 30 mature events
  
  # ------------------------------------------------------------
  # Complementary log-log GAM
  #
  # cloglog(pi_k(d)) = b_k(d)
  # ------------------------------------------------------------
  
  delay_model <- mgcv::gam(
    cbind(hits, risk - hits) ~
      s(
        delay_week,
        bs = "tp",
        k=4
      ),
    data = risk_data,
    family = binomial(link = "cloglog"),
    method = "REML"
  )
  
  #summary(delay_model)
  #plot(delay_model, pages = 1)
  
  # ============================================================
  # 4. REPORTING COMPLETENESS
  # ============================================================
  
  delay_grid <- tidyr::expand_grid(
    delay_week = 0:D
  )
  
  delay_grid <- delay_grid %>%
    arrange(delay_week)
  
  # Model matrix and fitted hazards
  X <- predict(delay_model, newdata = delay_grid, type = "lpmatrix")
  eta <- drop(X %*% coef(delay_model))
  hazard <- delay_model$family$linkinv(eta)
  
  # Cumulative reporting probability
  S <- cumprod(1 - hazard)
  rho <- 1 - S
  
  # Delta-method gradient
  w <- delay_model$family$mu.eta(eta) / (1 - hazard)
  G <- apply(sweep(X, 1, w, "*"), 2, cumsum)
  G <- sweep(G, 1, S, "*")
  
  # Asymptotic standard error
  V <- vcov(delay_model, unconditional = TRUE)
  se <- sqrt(rowSums((G %*% V) * G))
  
  # 95% confidence intervals
  delay_cdf <- delay_grid %>%
    mutate(
      hazard = hazard,
      rho = rho,
      rho_lower = pmax(0, rho - 2 * se),
      rho_upper = pmin(1, rho + 2 * se)
    )
  
  rho_vec <- c(rho_vec, as.numeric(delay_cdf$rho[1]))
  ###Table 
  
  regression_table <- df %>%
    filter(occurence_week >= T_start - (NW)*7) %>%
    group_by(occurence_week) %>%
    tally() %>%
    arrange(occurence_week) %>%
    ungroup() %>%
    mutate(delay_week = as.numeric((T-occurence_week)/7),
           delay_week = ifelse(delay_week >D, D, delay_week)) %>%
    left_join(delay_cdf, by = "delay_week") %>%
    mutate(log_rho = log(rho), t = 1:n())
  
  ##non-linear
  
  model_nb <- gam(
    n ~ s(t, bs = "tp", k=4) + offset(log_rho),
    family = nb(),
    method = "REML",
    data = regression_table
  )
  
  
  ###nowcast
  
  ### Just intensity
  pred_nowcast <- predict(
    model_nb,
    newdata = mutate(regression_table, log_rho = 0),
    type = "link",
    se.fit = TRUE,
    unconditional = TRUE
  )
  
  regression_table <- regression_table %>%
    mutate(
      fitted_reported = predict(
        model_nb,
        type = "response"
      ),
      nowcast = exp(pred_nowcast$fit),
      nowcast_rho = n / rho,
      nowcast_rho_low = n/rho_upper,
      nowcast_rho_up = n/rho_lower
    )
  
  #####data final
  
  data_final <- all_events %>%
    filter(occurence_week <= T_end + 2*D*7, 
           occurence_week >= T_start - (NW)*7) %>%
    group_by(occurence_week) %>%
    summarise(true_n = n( )) %>%
    left_join(regression_table, by = "occurence_week")
  
  #####Save nowcast and rho for comparison
  
  comparison_df <- data_final %>%
    dplyr::select(n, true_n, nowcast_rho, rho) %>%
    filter(rho < 0.999) %>%
    mutate(date = T)
  
  comparison_data <- rbind(comparison_data, comparison_df)
  
  p <- ggplot(data_final, aes(x = occurence_week)) +
    geom_line(
      aes(y = true_n, color = "True"),
      linewidth = 1
    ) +
    geom_line(
      aes(y = nowcast, color = "Intensity"),
      linewidth = 1
    ) +
    geom_line(
      aes(y = n, color = "Observed"),
      linewidth = 1
    ) +
    geom_line(
      aes(y = nowcast_rho, color = "Nowcast Y/rho"),
      linewidth = 1
    )+
    geom_ribbon(
      aes(ymin = nowcast_rho_low, ymax = nowcast_rho_up),
      fill = "red",
      alpha = 0.2
    )+
    scale_color_manual(
      values = c(
        "Observed" = "black",
        "True" = "blue",
        "Intensity" = "green",
        "Nowcast Y/rho" = "red"
      )
    ) +
    labs(
      x = "Occurrence week",
      y = "Event count",
      color = NULL,
      title = paste0("Nowcasting ", country_name, " ", T)
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "bottom"
    )
  
  print(p)
  
}

dev.off()

###comparison plot

comparison_data <- comparison_data %>%
  mutate(diff = (true_n - nowcast_rho))

comparison_plot <- ggplot(comparison_data, aes(x = rho)) +
  geom_point(
    aes(y = diff)
  ) +
  labs(
    x = "Rho",
    y = "True - Nowcast",
    color = NULL
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "bottom"
  )

#### Low rho

comparison_data <- comparison_data %>%
  filter(rho < 0.4)

comparison_low_rho <- ggplot(comparison_data, aes(x = rho)) +
  geom_point(
    aes(y = diff, color = n)
  ) +
  scale_color_gradient(low = "red", high = "green")+
  labs(
    x = "Rho",
    y = "True - Nowcast",
    color = "Reported events"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "bottom"
  )


####save plot 

ggsave(
  filename = "Memo_plot/comparison.pdf",
  plot = comparison_plot,
  width = 7,
  height = 5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = "Memo_plot/comparison_low_rho.pdf",
  plot = comparison_low_rho,
  width = 7,
  height = 5,
  units = "in",
  device = cairo_pdf
)


###plot rho

plot(rho_vec)
