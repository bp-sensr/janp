bootstrap_svabu <- function(data, formula, n_boot = 500) {

  # Fit original model
  fit <- svabu(
    formula,
    data = data,
    zeroinfl = TRUE
  )

  est <- coef(fit)

  # Bootstrap
  boot_est <- map_dfr(seq_len(n_boot), function(i) {

    # resample locations, not individual observations
    boot_locations <- sample(
      unique(data$location),
      size = n_distinct(data$location),
      replace = TRUE
    )

    boot_data <- map_dfr(
      boot_locations,
      ~ data |> filter(location == .x)
    )

    out <- tryCatch({

      boot_fit <- svabu(
        formula,
        data = boot_data,
        zeroinfl = TRUE
      )

      tibble(
        term = names(coef(boot_fit)),
        estimate = as.numeric(coef(boot_fit))
      )

    }, error = function(e) {
      NULL
    })

    out
  })

  # Calculate bootstrap statistics
  results <- boot_est |>
    group_by(term) |>
    summarise(
      boot_se = sd(estimate, na.rm = TRUE),
      conf.low = quantile(estimate, 0.025, na.rm = TRUE),
      conf.high = quantile(estimate, 0.975, na.rm = TRUE),
      n_boot = sum(is.finite(estimate)),
      .groups = "drop"
    )

  results |>
    mutate(
      estimate = est[match(term, names(est))],
      std.error = boot_se,
      z.value = estimate / std.error,
      p.value = 2 * pnorm(-abs(z.value))
    ) |>
    select(
      term,
      estimate,
      std.error,
      conf.low,
      conf.high,
      z.value,
      p.value,
      n_boot
    )
}
