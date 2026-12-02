data <- read.csv(
  file.choose(),
  sep = ",",
  header = TRUE,
  colClasses = "character",
  check.names = FALSE
)

# Первый столбец — номера дней
days <- as.numeric(data[[1]])

# Второй столбец — значения временного ряда
values <- data[[2]]

# Удаляем обычные и неразрывные пробелы
values <- gsub("[[:space:]\u00A0\u202F]", "", values)

# Заменяем десятичную запятую на точку
values <- gsub(",", ".", values, fixed = TRUE)

# Преобразуем текст в числа
dt1 <- as.numeric(values)

# Количество наблюдений и рядов
n <- length(dt1)
c <- 1
results <- list()

m <- 3

# Общая функция расчёта MAPE
# Используем одинаковые дни для всех методов
calc_mape <- function(actual, forecast) {
  valid <- is.finite(actual) &
    is.finite(forecast) &
    actual != 0
  
  if (!any(valid)) return(NA_real_)
  
  mean(abs((actual[valid] - forecast[valid]) /
             actual[valid]))
}
calc_rmse <- function(actual, forecast) {
  len <- min(length(actual), length(forecast))
  actual <- actual[seq_len(len)]
  forecast <- forecast[seq_len(len)]
  valid <- is.finite(actual) & is.finite(forecast) & actual != 0
  if(!any(valid))
  {
    return(NA_real_)
  }
  sqrt(mean((actual[valid] - forecast[valid])^2))
}
# Внешний цикл по dt
for (d in seq_len(c)) {
  
  dt <- as.numeric(get(paste0("dt", d)))
  n <- length(dt)
  
  if (n <= m) {
    cat("Недостаточно данных для dt", d, "\n")
    next
  }
  
  # METHOD 1: RANDOM
  
  ut1 <- c(NA_real_, dt)
  
  # METHOD 2: MEAN
  
  ut2 <- c(NA_real_, rep(mean(dt, na.rm = TRUE), n))
  
  # METHOD 3: MOVING
  
  ut3 <- rep(NA_real_, n + 1)
  
  for (j in (m + 1):(n + 1)) {
    ut3[j] <- mean(dt[(j - m):(j - 1)], na.rm = TRUE)
  }
  
  # METHOD 4: BROWN
  
  great_alpha <- NA_real_
  great_MAPE4 <- Inf
  great_ut4 <- rep(NA_real_, n + 1)
  
  for (a in 1:999) {
    
    alpha_test <- a / 1000
    ut4_test <- rep(NA_real_, n + 1)
    ut4_test[1] <- dt[1]
    
    for (j in 1:n) {
      ut4_test[j + 1] <-
        alpha_test * dt[j] +
        (1 - alpha_test) * ut4_test[j]
    }
    
    eval_days <- (m + 1):n
    
    MAPE4_test <- calc_mape(
      dt[eval_days],
      ut4_test[eval_days]
    )
    
    if (is.finite(MAPE4_test) &&
        MAPE4_test < great_MAPE4) {
      great_MAPE4 <- MAPE4_test
      great_alpha <- alpha_test
      great_ut4 <- ut4_test
    }
  }
  
  ut4 <- great_ut4
  MAPE4 <- great_MAPE4
  
  # METHOD 5: BROWN LINEAR
  
  great_beta <- NA_real_
  great_MAPE5 <- Inf
  great_ut5 <- rep(NA_real_, n + 1)
  
  for (b in 1:999) {
    
    beta_test <- b / 1000
    
    ut5_test <- rep(NA_real_, n + 1)
    et5_test <- rep(NA_real_, n + 1)
    bt_test <- rep(NA_real_, n + 1)
    
    ut5_test[1] <- dt[1]
    et5_test[1] <- 0
    bt_test[1] <- dt[2] - dt[1]
    
    for (j in 1:n) {
      
      ut5_test[j + 1] <-
        ut5_test[j] +
        bt_test[j] +
        (1 - beta_test^2) * et5_test[j]
      
      bt_test[j + 1] <-
        bt_test[j] +
        et5_test[j] * (1 - beta_test)
      
      if (j < n) {
        et5_test[j + 1] <-
          dt[j + 1] - ut5_test[j + 1]
      }
    }
    
    eval_days <- (m + 1):n
    
    MAPE5_test <- calc_mape(
      dt[eval_days],
      ut5_test[eval_days]
    )
    
    if (is.finite(MAPE5_test) &&
        MAPE5_test < great_MAPE5) {
      great_MAPE5 <- MAPE5_test
      great_beta <- beta_test
      great_ut5 <- ut5_test
    }
  }
  
  ut5 <- great_ut5
  MAPE5 <- great_MAPE5
  
  # ==========================================
  # CALCULATE MAPE FOR ALL FIVE METHODS
  # ==========================================
  
  eval_days <- (m + 1):n
  ut1[1] <- NA
  ut2[1] <- NA
  ut3[1] <- NA
  ut4[1] <- NA
  ut5[1] <- NA
  ut3[2] <- ut3[4]
  ut3[3] <- ut3[4]
  MAPE1 <- calc_mape(dt[eval_days], ut1[eval_days])
  MAPE2 <- calc_mape(dt[eval_days], ut2[eval_days])
  MAPE3 <- calc_mape(dt[eval_days], ut3[eval_days])
  RMSE1 <- calc_rmse(dt, ut1)
  RMSE2 <- calc_rmse(dt, ut2)
  RMSE3 <- calc_rmse(dt, ut3)
  RMSE4 <- calc_rmse(dt, ut4)
  RMSE5 <- calc_rmse(dt, ut5)
  # ==========================================
  # TABLE
  # ==========================================
  
  methods <- c(
    "random",
    "mean",
    paste0("moving (m=", m, ")"),
    paste0("braun (alpha=", great_alpha, ")"),
    paste0("braun lin (beta=", great_beta, ")")
  )
  
  mape_values <- c(
    MAPE1, MAPE2, MAPE3, MAPE4, MAPE5
  )
  
  ut_list <- list(ut1, ut2, ut3, ut4, ut5)
  
  table_result <- data.frame(
    method = methods,
    MAPE = mape_values
  )
  
  results[[d]] <- table_result
  
  cat("\n========== dt", d, "==========\n")
  print(table_result, row.names = FALSE, digits = 6)
  
  # ==========================================
  # FIND THE BEST METHOD
  # ==========================================
  
  valid_methods <- which(is.finite(mape_values))
  
  if (length(valid_methods) == 0) {
    cat("Нет корректных значений MAPE\n")
    next
  }
  
  best_index <- valid_methods[
    which.min(mape_values[valid_methods])
  ]
  
  best_ut <- ut_list[[best_index]]
  
  cat("Лучший метод:", methods[best_index], "\n")
  cat("Минимальный MAPE:", mape_values[best_index], "\n")
  
  # ==========================================
  # PLOT: dt AND BEST ut
  # ==========================================
  
  x_dt <- seq_len(n)
  x_ut <- seq_len(length(best_ut))
  
  y_range <- range(c(dt, best_ut), na.rm = TRUE)
  
  plot(
    x_dt, dt,
    type = "l",
    col = "black",
    lwd = 2,
    xlim = c(1, n + 1),
    ylim = y_range,
    main = paste("dt", d, "-", methods[best_index]),
    xlab = "День",
    ylab = "Значение"
  )
  
  lines(
    x_ut, best_ut,
    col = "blue",
    lwd = 2
  )
  
  legend(
    "topleft",
    legend = c("Исходные данные dt", "Прогноз ut"),
    col = c("black", "blue"),
    lty = 1,
    lwd = 2
  )
}