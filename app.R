# ────────────────────────────────────────────────────────────────────────────────
# COMFA-OA Shiny app
# Updated from the newer COMFA-OA version:
#   - COMFA_OA calculation uses comfa_oa_compute()
#   - CET is also calculated and displayed/exported
#   - convection coefficient uses max(free convection, forced convection)
#   - clo and wind speed floors are handled inside the calculator
#   - Revised UI: user-friendly cards, icons/emojis, color blocks
# ────────────────────────────────────────────────────────────────────────────────

library(shiny)
library(DT)
library(readxl)

# [Set up function]
comfa_oa_compute <- function(input_df, output_path = NULL) {
  
  ###################Set up input parameters################
  # --- helpers ---
  # Vr - Xiaoyu Li's COMFA-O method (Mathematical Expectation for 0-360 wind)
  Vr_function <- function(Vac, Ws) {
    mapply(function(Vac_i, Ws_i) {
      integrand <- function(theta) sqrt(Vac_i^2 + Ws_i^2 - 2 * Vac_i * Ws_i * cos(theta))
      (1 / (2 * pi)) * integrate(integrand, lower = 0, upper = 2 * pi)$value
    }, Vac, Ws)
  }
  
  # [Purpose] tsf (clothes surface temperature) ~ (METc,Ta,Pv) Ominvar method
  # only used for basic sweat
  Tsf_Ominivar_function <- function(METc, Pv, Ta) {
    35.7 - 0.028 * (METc) -
      0.155 * (METc - 3.05e-3 * (5733 - 6.99 * (METc) - 1000 * Pv) -
                 0.42 * ((METc) - 58.15) - 1.7e-5 * METc * (5867 - 1000 * Pv) -
                 0.0014 * METc * (34 - Ta))
  }
  ###################Set up input parameters finished#######
  
  # ----- Internal core calculator so we can reuse it for CET -----
  compute_core <- function(df) {
    
    # Input
    Ta          <- df$Ta            # Celsius
    Rh          <- df$Rh            # %
    clo         <- df$clo           # clo
    Tmrt        <- df$Tmrt          # Celsius
    METs        <- df$METs          # in met
    Age         <- df$Age
    sex_raw     <- df$sex           # "male" = 1, "female" = 2
    Ws          <- df$Ws            # m/s
    Height      <- df$Height        # meter
    Weight      <- df$Weight        # kg
    bodyPosture <- df$bodyPosture   # sitting / standing / crouching
    
    # Input data correction part
    # ---- enforce minimum clothes insulation ----
    clo_min <- 0.01
    df$clo_raw <- df$clo
    df$clo[is.na(df$clo)] <- clo_min
    df$clo <- pmax(df$clo, clo_min)
    clo <- df$clo
    
    # ---- enforce minimum wind speed (Ws) >= 0.1 m/s ----
    ws_min <- 0.1
    df$Ws_raw <- df$Ws
    df$Ws[is.na(df$Ws)] <- ws_min
    df$Ws <- pmax(df$Ws, ws_min)
    Ws <- df$Ws
    
    #####################COMFA_OA Calculation##############################
    
    # Stefan-Boltzmann constant
    kB <- 5.67e-08
    
    # Radiation efficiency
    bp <- tolower(as.character(bodyPosture))
    rad_eff <- ifelse(
      is.na(bp),
      0.895,
      ifelse(
        bp == "sitting",
        0.691,
        ifelse(
          bp == "standing",
          0.895,
          ifelse(bp == "crouching", 0.6, 0.895)
        )
      )
    )
    
    # Barometric pressure
    pBaroHPA_setting <- 1013.25
    pBaroHPA <- 1013.25
    
    # Vapour pressure
    Pv <- ((0.6108 * (exp((17.269 * Ta) / (Ta + 237.3)))) * (Rh / 100))
    
    # Revised Harris-Benedict
    sex_char <- tolower(as.character(sex_raw))
    sex_is_male <- (sex_char %in% c("male", "m")) | (sex_raw %in% c(1, "1"))
    sex_std <- ifelse(sex_is_male, 1, 2)
    
    rmr <- ifelse(
      sex_is_male,
      9.65 * Weight + 573 * Height - 5.8 * Age + 260,
      7.38 * Weight + 607 * Height - 2.31 * Age + 43
    )
    
    Q_met_min <- rmr / 24 * 1.163
    
    ### Optimized Kozey formula
    VO2_original <- 3.5
    VO2_corrected <- rmr / 1440 / 5 / Weight * 1000
    METc <- 1 + (METs - 1) * (VO2_original / VO2_corrected)
    
    # BSA: 3D scan 2010
    BSA <- ifelse(
      sex_is_male,
      79.8106 * (Height * 100)^0.7271 * Weight^0.3980 / 10000,
      84.4673 * (Height * 100)^0.6997 * Weight^0.4176 / 10000
    )
    
    # Relative speed function
    Vac <- ifelse(METs >= 1.5, 0.0052 * (METs * 58.15 - 58.15 * 1.5), 0)
    
    # Vr - Xiaoyu Li's COMFA-O method
    Vr <- Vr_function(Vac, Ws)
    
    ### get the data from clo
    Rco <- 0.155 * clo / 0.082 * 100
    Rcvo <- Rco * 2.74524064171123
    
    Trans <- 100
    Rcv <- Rcvo * (-0.8 * (1 - exp(-Vr / 1.095)) + 1)
    Rc <- Rco * (-0.37 * (1 - exp(-Vr / 0.72)) + 1)
    
    # M: Metabolic energy (W/m2)
    f <- (0.15 - (0.0173 * Pv)) - (0.0014 * Ta)
    
    ### Qmet, avoid underestimation of Q_met by applying the RMR as minimum
    Q_met_raw <- (1 - f) * (rmr / 24 * 1.163) * (METc * 58.15) / 80
    Q_met <- ifelse(Q_met_raw <= Q_met_min, Q_met_min, Q_met_raw)
    
    ##################COMFA-O Tmrt Method#######################
    
    # COMFA - kabs
    kabs_labs_totl <- (Tmrt + 273.15)^4 * (5.67e-8 * 0.98)
    
    # COMFA - Rabs
    Rabs <- kabs_labs_totl * rad_eff
    
    # Tc: core temperature
    Tc <- ifelse(
      Age < 20,
      36.5 + (0.0043 * Q_met),
      ifelse(
        sex_is_male,
        (36.5 + (0.0043 * Q_met)) - 0.0060 * (Age - 20),
        (36.5 + (0.0043 * Q_met)) - 0.0066 * (Age - 20)
      )
    )
    
    # Tsk formula
    Tsk_high <- 12.2 + 0.020 * Ta + 0.044 * Tmrt + 0.194 * Pv -
      0.253 * Vr + 0.00297 * METc * 58.15 + 0.513 * Tc
    
    Tsk_low <- 7.2 + 0.064 * Ta + 0.061 * Tmrt + 0.198 * Pv -
      0.348 * Vr + 0.616 * Tc
    
    Tsk_mid <- (7.2 + 0.064 * Ta + 0.061 * Tmrt + 0.198 * Pv -
                  0.348 * Vr + 0.616 * Tc) +
      2.5 * ((12.2 + 0.020 * Ta + 0.044 * Tmrt + 0.194 * Pv -
                0.253 * Vr + 0.513 * Tc) -
               (7.2 + 0.064 * Ta + 0.061 * Tmrt + 0.198 * Pv -
                  0.348 * Vr + 0.616 * Tc)) * (clo - 0.2)
    
    Tsk <- ifelse(clo >= 0.6, Tsk_high,
                  ifelse(clo > 0.2, Tsk_mid, Tsk_low))
    
    # TRemitted: The emitted terrestrial radiation
    Re <- 11333 * Vr
    
    Ra <- ifelse(
      Re > 40000,
      (0.17 / ((0.71^0.33) * 0.000022 * 0.0266 * (Re^0.805))),
      ifelse(
        Re < 4000,
        (0.17 / ((0.71^0.33) * 0.000022 * 0.683 * (Re^0.466))),
        (0.17 / ((0.71^0.33) * 0.000022 * 0.193 * (Re^0.618)))
      )
    )
    
    #############################Sweat heat loss##################
    
    f_clo_area <- (173.51 * clo - 2.36 - 100.76 * clo * clo + 19.28 * clo^3.0) / 100.0
    f_clo_area <- ifelse(f_clo_area >= 1, 1, f_clo_area)
    f_clo_area <- pmax(f_clo_area, 0)
    
    fCloAreaExpansion <- 1 + (0.31 * clo)
    
    areaClo <- BSA * f_clo_area + BSA * (fCloAreaExpansion - 1.0)
    areaNude <- BSA * (1.0 - f_clo_area)
    
    # Clothes surface temperature
    Tsf <- (((Tsk - Ta) / (Rc + Ra)) * Ra) + Ta
    
    # Convective heat transfer coefficients for free convection
    h_c_free <- 2.38 * (Tsf - Ta)^0.25
    h_c_free[is.nan(h_c_free)] <- -999
    
    # Convective heat transfer coefficient: forced convection
    h_c_forced <- 2.67 + 6.5 * Vr^0.67
    h_c_forced <- h_c_forced * (pBaroHPA / pBaroHPA_setting)^0.55
    
    # Final hConv
    hConv <- pmax(h_c_free, h_c_forced)
    
    # Convection
    Q_conv_bare <- hConv * (Ta - Tsk) * areaNude
    Q_conv_clo <- hConv * (Ta - Tsf) * areaClo
    Conv <- -(Q_conv_bare + Q_conv_clo) / BSA
    
    # Radeff method
    TRemitted <- rad_eff * ((0.95 * (kB) * ((Tsk + 273.15)^4)))
    
    # Basal sweat estimation
    Tsf_Ominivar <- Tsf_Ominivar_function(METc, Pv, Ta)
    T_cl <- 29.187 - clo * (17.447 + 0.0011 * Pv * 1000 + 0.0504 * Ta)
    h_cl <- 6.45 / clo
    
    # Clothed vs. nude ratio
    f_cl <- ifelse(clo < 0.5, 1 + 0.2 * clo, 1.05 + 0.1 * clo)
    
    # Maximum evaporation
    E_max <- (16.7 + 0.371 * clo * h_cl^2) * (4.13 - 0.001 * Pv * 1000)
    
    # Required evaporation
    E_req <- 232.6 -
      f_cl * hConv * (T_cl - Ta) -
      3.96 * 10^(-8) * f_cl * ((T_cl + 273.15)^4 - (Tmrt + 273.15)^4)
    
    # Basal sweat rate before adjustment
    Es_b <- 36.75 + 0.3818 * E_req - 0.2175 * E_max
    Es_b <- ifelse(E_req <= 0, 0, Es_b)
    
    # Beta coefficient
    beta_sweat <- ifelse(
      Es_b >= 200,
      1,
      ifelse(Es_b > 150, 0.5, ifelse(Es_b >= 0, 0.333, 0))
    )
    
    # Final: Total sweat heat loss calculation
    q_sweat_basal <- ifelse(
      Age >= 20,
      (0.675 * beta_sweat / ((1 + 0.155 * clo * (4.6 + hConv + 0.046 * Tmrt))) * Es_b) *
        (1 - (0.005 * (Age - 20))),
      (0.675 * beta_sweat / ((1 + 0.155 * clo * (4.6 + hConv + 0.046 * Tmrt))) * Es_b)
    )
    
    q_sweat_basal <- ifelse((Q_met + Rabs - Conv - TRemitted) < 20, 0, q_sweat_basal)
    
    q_sweat_act <- ifelse(
      Age >= 20,
      0.42 * (Q_met - 58.15) * (1 - (0.005 * (Age - 20))),
      0.42 * (Q_met - 58.15)
    )
    
    q_sweat_act <- ifelse(q_sweat_act <= 0, 0, q_sweat_act)
    
    # Evaporative heat loss through sweat
    Es <- q_sweat_act + q_sweat_basal
    Es <- ifelse(E_req <= 0, 0, Es)
    
    qs <- 0.6108 * (exp((17.269 * Tsk) / (Tsk + 237.3)))
    
    # Evaporative heat loss
    Ei <- (1.16 * 2442) * ((qs - Pv) / (7700 + Rcv + (0.92 * Ra)))
    Em <- (1.16 * 2442) * ((qs - Pv) / (Rcv + (0.92 * Ra)))
    
    Evap <- Es + Ei
    Evap <- ifelse(Evap < Em, Evap, Em)
    
    BMI <- Weight / (Height)^2
    
    BF <- ifelse(
      sex_is_male,
      (1.39 * BMI) + (0.16 * Age) - 19.34,
      (1.39 * BMI) + (0.16 * Age) - 9
    )
    
    Tc_diff <- ifelse(Tc <= 37, 37 - Tc, 0)
    Tsk_diff <- ifelse(Tsk <= 33, 33 - Tsk, 0)
    
    # Set the threshold of shivering
    cold_signal <- ifelse((Q_met + Rabs - Conv - Evap - TRemitted) < (-15), 1, 0)
    
    Qshiv <- cold_signal * (155.5 * Tc_diff + 47 * Tsk_diff - 1.57 * Tsk_diff^2) / BF^0.5
    
    # Compute COMFA-OA
    comfa_oa <- Q_met + Rabs - Conv - Evap - TRemitted + Qshiv
    
    data.frame(COMFA_OA = comfa_oa, check.names = FALSE)
  }
  
  # ---------- Compute COMFA_OA for the provided data ----------
  df_main <- input_df
  out_core <- compute_core(df_main)
  comfa_vec <- out_core$COMFA_OA
  
  # ---------- CET: solve for Ta that reproduces COMFA_OA under reference ----------
  # Reference condition:
  # Tmrt = Ta, Ws = 0.3 m/s, Rh = 50%, clo = 0.9, sex = 1,
  # Height = 1.75, Weight = 75, Age = 65, METs = 2.3, bodyPosture = standing
  
  ref_constants <- list(
    Rh = 50,
    clo = 0.9,
    sex = 1,
    Height = 1.75,
    Weight = 75,
    Age = 65,
    METs = 2.3,
    bodyPosture = "standing",
    Ws = 0.3
  )
  
  make_ref_df <- function(Ta_guess, n = 1L) {
    data.frame(
      Ta = rep(Ta_guess, n),
      Rh = rep(ref_constants$Rh, n),
      clo = rep(ref_constants$clo, n),
      Tmrt = rep(Ta_guess, n),
      METs = rep(ref_constants$METs, n),
      Age = rep(ref_constants$Age, n),
      sex = rep(ref_constants$sex, n),
      Ws = rep(ref_constants$Ws, n),
      Height = rep(ref_constants$Height, n),
      Weight = rep(ref_constants$Weight, n),
      bodyPosture = rep(ref_constants$bodyPosture, n),
      check.names = FALSE
    )
  }
  
  solve_cet_for_target <- function(target_comfa, ta_center = 21, init_width = 20, max_expand = 5) {
    
    f <- function(ta_scalar) {
      ref_df <- make_ref_df(ta_scalar, n = 1L)
      compute_core(ref_df)$COMFA_OA[1] - target_comfa
    }
    
    low <- ta_center - init_width
    high <- ta_center + init_width
    
    eval_f <- function(x) {
      val <- suppressWarnings(f(x))
      if (!is.finite(val)) NA_real_ else val
    }
    
    f_low <- eval_f(low)
    f_high <- eval_f(high)
    
    expanded <- 0L
    sign_change <- is.finite(f_low) && is.finite(f_high) && (sign(f_low) != sign(f_high))
    
    while (!sign_change && expanded < max_expand) {
      low <- low - init_width
      high <- high + init_width
      f_low <- eval_f(low)
      f_high <- eval_f(high)
      sign_change <- is.finite(f_low) && is.finite(f_high) && (sign(f_low) != sign(f_high))
      expanded <- expanded + 1L
    }
    
    if (!sign_change) {
      grid <- seq(low, high, by = 1)
      vals <- vapply(grid, eval_f, numeric(1))
      ok <- which(is.finite(vals))
      
      if (length(ok) >= 2) {
        idx <- which(sign(vals[ok][-1]) != sign(vals[ok][-length(ok)]))
        
        if (length(idx) >= 1) {
          i1 <- ok[idx[1]]
          i2 <- ok[idx[1] + 1]
          low <- grid[i1]
          high <- grid[i2]
          f_low <- vals[i1]
          f_high <- vals[i2]
          sign_change <- TRUE
        }
      }
    }
    
    if (!sign_change) return(NA_real_)
    
    out <- try(
      uniroot(f, lower = low, upper = high, tol = 1e-04, maxiter = 200),
      silent = TRUE
    )
    
    if (inherits(out, "try-error")) NA_real_ else out$root
  }
  
  # Vectorize CET over rows
  ta_center_vec <- df_main$Ta
  cet_vals <- mapply(
    solve_cet_for_target,
    target_comfa = comfa_vec,
    ta_center = ta_center_vec
  )
  
  out <- df_main
  out[["COMFA_OA"]] <- comfa_vec
  out[["CET"]] <- as.numeric(cet_vals)
  
  if (!is.null(output_path)) {
    write.csv(out, output_path, row.names = FALSE)
  }
  
  return(out)
}

# ── UI ─────────────────────────────────────────────────────────────────────────
model_url <- "https://github.com/xiaoyu-li-666/COMFA-OA-model"

comfort_bands <- data.frame(
  minimum = c(-Inf, -192, -120, -49, 23, 94, 166),
  vote = c("−3", "−2", "−1", "0", "+1", "+2", "+3"),
  sensation = c("Cold", "Cool", "Slightly cool", "Neutral", "Slightly warm", "Warm", "Hot"),
  range = c("< −192", "−192 to −121", "−120 to −50", "−49 to 22", "23 to 93", "94 to 165", "> 165"),
  stress = c("High cold stress", "Medium cold stress", "Slight cold stress", "Thermally neutral",
             "Slight heat stress", "Medium heat stress", "High heat stress"),
  tone = c("cold-strong", "cold-medium", "cold-light", "neutral",
           "heat-light", "heat-medium", "heat-strong")
)

model_link <- function(label, fragment = "") {
  tags$a(
    class = "model-link",
    href = paste0(model_url, fragment),
    target = "_blank",
    rel = "noopener noreferrer",
    label,
    span(class = "link-arrow", "aria-hidden" = "true", "↗")
  )
}

input_section <- function(title, id, illustration, ...) {
  tags$section(
    class = "panel-card input-card",
    "aria-labelledby" = id,
    div(
      class = "input-heading",
      h2(id = id, title),
      tags$img(src = paste0(illustration, ".png"), class = "section-art", alt = "",
               width = 104, height = 74)
    ),
    div(class = "field-grid", ...)
  )
}

threshold_table <- function(active_band = NA_integer_) {
  tags$table(
    class = "reference-table thresholds",
    "aria-label" = "COMFA-OA thermal stress thresholds",
    tags$thead(tags$tr(
      tags$th(scope = "col", "Predicted TSV"),
      tags$th(scope = "col", "Energy balance (W/m²)"),
      tags$th(scope = "col", "Thermal stress")
    )),
    tags$tbody(lapply(seq_len(nrow(comfort_bands)), function(i) {
      band <- comfort_bands[i, ]
      current <- isTRUE(i == active_band)
      tags$tr(
        class = if (current) "current-band",
        "aria-current" = if (current) "true",
        tags$th(
          scope = "row",
          span(
            class = "vote-cell",
            span(class = paste("band-vote", band$tone), band$vote),
            span(class = "band-sensation", band$sensation)
          )
        ),
        tags$td(class = "band-range", band$range),
        tags$td(band$stress)
      )
    }))
  )
}

cet_reference <- list(
  "Air and mean radiant temperatures" = "Equal (Ta = Tmrt)",
  "Relative humidity" = "50%",
  "Wind speed" = "0.3 m/s (≈0.5 m/s at 10 m)",
  "Age" = "65 years",
  "Sex" = "Male",
  "Height" = "1.75 m",
  "Weight" = "75 kg",
  "Metabolic rate" = "2.3 MET",
  "Clothing insulation" = "0.9 clo",
  "Posture" = "Standing"
)

metric_card <- function(label, value, unit, description, primary = FALSE) {
  div(
    class = paste("metric-card", if (primary) "energy-card" else "temperature-card"),
    h3(label),
    div(class = "metric-reading",
        span(class = "metric-value", value), span(class = "metric-unit", unit)),
    p(description)
  )
}

ui <- fluidPage(
  title = "COMFA-OA Calculator",
  tags$head(tags$link(rel = "stylesheet", type = "text/css", href = "calculator.css")),
  div(
    class = "app-shell",
    tags$header(
      class = "app-header",
      div(
        class = "masthead",
        span(class = "brand", span(class = "brand-mark", "aria-hidden" = "true"), "COMFA-OA"),
        model_link("Model documentation")
      ),
      div(
        class = "hero",
        div(
          class = "hero-copy",
          h1("COMFA-OA Calculator"),
          p("Estimate outdoor thermal comfort for older adults using energy balance and its equivalent temperature.")
        ),
        div(class = "hero-rings", "aria-hidden" = "true", span(), span(), span())
      )
    ),
    tags$main(
      tabsetPanel(
        id = "main_tabs",
        type = "tabs",
        tabPanel(
          "Single calculation",
          div(
            class = "calculator-grid",
            div(
              class = "input-column",
              input_section(
                "Environmental conditions", "environment-heading", "environment",
                numericInput("Ta", "Air temperature (°C)", 25, width = "100%"),
                numericInput("Rh", "Relative humidity (%)", 50, width = "100%"),
                numericInput("Tmrt", "Mean radiant temperature (°C)", 30, width = "100%"),
                numericInput("Ws", "Wind speed (m/s)", 0.5, width = "100%"),
                numericInput("clo", "Clothing insulation (clo)", 0.6, width = "100%")
              ),
              input_section(
                "Personal characteristics", "personal-heading", "personal",
                numericInput("Age", "Age (years)", 30, width = "100%"),
                selectInput("sex", "Sex", c("Male" = "male", "Female" = "female"),
                            width = "100%", selectize = FALSE),
                numericInput("Height", "Height (m)", 1.75, width = "100%"),
                numericInput("Weight", "Weight (kg)", 70, width = "100%")
              ),
              input_section(
                "Activity and posture", "activity-heading", "activity",
                numericInput("METs", "Metabolic rate (MET)", 1.2, width = "100%"),
                selectInput(
                  "bodyPosture", "Posture",
                  c("Standing" = "standing", "Sitting" = "sitting", "Crouching" = "crouching"),
                  width = "100%", selectize = FALSE
                )
              ),
              actionButton(
                "calc", tagList("Calculate COMFA-OA / CET", span("aria-hidden" = "true", "→")),
                class = "btn-primary calculate-button"
              )
            ),
            div(
              class = "result-column",
              tags$section(
                class = "panel-card result-panel",
                "aria-labelledby" = "results-heading",
                h2(id = "results-heading", "Results"),
                uiOutput("result_cards", "aria-live" = "polite")
              ),
              tags$section(
                class = "panel-card reference-panel",
                "aria-labelledby" = "reference-heading",
                h2(id = "reference-heading", "Interpret your results"),
                div(
                  class = "reference-block",
                  h3("COMFA-OA thermal stress thresholds"),
                  p("Match the energy balance rounded to the nearest whole W/m². TSV is the predicted thermal sensation vote."),
                  uiOutput("comfort_thresholds")
                ),
                tags$details(
                  class = "cet-reference",
                  open = NA,
                  tags$summary("CET reference conditions"),
                  p("CET is the air temperature that produces the same energy balance under these conditions."),
                  tags$table(
                    class = "reference-table cet-table",
                    "aria-label" = "Standardized conditions for CET",
                    tags$thead(tags$tr(tags$th(scope = "col", "Parameter"),
                                       tags$th(scope = "col", "Reference value"))),
                    tags$tbody(lapply(names(cet_reference), function(parameter) {
                      tags$tr(tags$th(scope = "row", parameter), tags$td(cet_reference[[parameter]]))
                    }))
                  )
                ),
                model_link("View COMFA-OA reference condition", "#notes")
              )
            )
          )
        ),
        tabPanel(
          "Batch calculation",
          div(
            class = "calculator-grid batch-grid",
            tags$section(
              class = "panel-card batch-input",
              h2("Upload input file"),
              p("Upload a CSV, TXT, TSV, XLSX, or XLS file."),
              fileInput("csv", "Choose your input file",
                        accept = c(".csv", ".txt", ".tsv", ".xlsx", ".xls"), width = "100%"),
              div(
                class = "batch-actions",
                actionButton("run_batch", "Run COMFA-OA", class = "btn-primary"),
                downloadButton("download_example", "Download example input", class = "btn-default")
              )
            ),
            tags$section(
              class = "panel-card batch-results",
              div(
                class = "batch-result-heading",
                h2("Batch results"),
                downloadButton("download", "Download results", class = "btn-default")
              ),
              DTOutput("tbl")
            )
          )
        )
      )
    )
  )
)

# ── Server ─────────────────────────────────────────────────────────────────────
server <- function(input, output, session) {
  
  single_df <- reactive({
    data.frame(
      Ta          = input$Ta,
      Rh          = input$Rh,
      clo         = input$clo,
      Tmrt        = input$Tmrt,
      METs        = input$METs,
      Age         = input$Age,
      sex         = input$sex,
      Ws          = input$Ws,
      Height      = input$Height,
      Weight      = input$Weight,
      bodyPosture = input$bodyPosture,
      stringsAsFactors = FALSE
    )
  })
  
  single_res <- eventReactive(input$calc, {
    comfa_oa_compute(single_df())
  })
  
  single_result <- reactive({
    res <- single_res()
    comfa_value <- round(res$COMFA_OA, 2)
    list(
      comfa_value = comfa_value,
      cet_value = round(res$CET, 2),
      band = if (is.finite(comfa_value)) {
        findInterval(round(comfa_value), comfort_bands$minimum)
      } else {
        NA_integer_
      }
    )
  })

  output$result_cards <- renderUI({
    if (is.null(input$calc) || input$calc == 0) {
      return(tagList(
        div(
          class = "metric-grid",
          metric_card("COMFA-OA", "—", "W/m²", "Energy balance", primary = TRUE),
          metric_card("CET", "—", "°C", "Equivalent temperature")
        ),
        p(class = "result-hint", "Select Calculate to see your results.")
      ))
    }

    res <- single_result()
    energy <- if (is.finite(res$comfa_value)) sprintf("%.2f", res$comfa_value) else "—"
    temperature <- if (is.finite(res$cet_value)) sprintf("%.2f", res$cet_value) else "—"
    stress <- if (is.na(res$band)) "Result unavailable" else comfort_bands$stress[res$band]
    cet_note <- if (is.finite(res$cet_value)) "Equivalent temperature" else "Result unavailable"

    div(
      class = "metric-grid",
      metric_card("COMFA-OA", energy, "W/m²", stress, primary = TRUE),
      metric_card("CET", temperature, "°C", cet_note)
    )
  })

  output$comfort_thresholds <- renderUI({
    if (is.null(input$calc) || input$calc == 0) {
      return(threshold_table())
    }

    threshold_table(single_result()$band)
  })

  # Required input columns after cleaning
  canonical_names <- c(
    "Ta", "Rh", "clo", "Tmrt", "METs", "Age", "sex",
    "Ws", "Height", "Weight", "bodyPosture"
  )
  
  # Helper: clean common column names from the downloadable template or older files
  clean_columns <- function(df) {
    lut <- list(
      "^\\s*Ta(\\s*\\(.*\\))?"       = "Ta",
      "^\\s*Rh"                      = "Rh",
      "^\\s*clo$"                    = "clo",
      "^\\s*Tmrt(\\s*\\(.*\\))?"     = "Tmrt",
      "^\\s*MET"                     = "METs",
      "^\\s*Age"                     = "Age",
      "^\\s*Sex"                     = "sex",
      "^\\s*(Wind|Ws)"               = "Ws",
      "^\\s*Height"                  = "Height",
      "^\\s*Weight"                  = "Weight",
      "^\\s*(Posture|bodyPosture)"   = "bodyPosture"
    )
    
    for (pat in names(lut)) {
      hit <- grepl(pat, names(df), ignore.case = TRUE)
      names(df)[hit] <- lut[[pat]]
    }
    
    df
  }
  
  # Helper: read CSV / TSV / XLSX
  read_uploaded_table <- function(path, original_name) {
    ext <- tolower(tools::file_ext(original_name))
    
    if (ext %in% c("xlsx", "xls")) {
      validate(
        need(
          requireNamespace("readxl", quietly = TRUE),
          "Excel upload requires the readxl package. Install it with install.packages('readxl'), or upload a CSV file."
        )
      )
      df <- as.data.frame(readxl::read_excel(path))
    } else if (ext %in% c("tsv", "txt")) {
      df <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    } else {
      df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
    }
    
    df
  }
  
  batch_data <- reactive({
    req(input$csv)
    
    df <- read_uploaded_table(input$csv$datapath, input$csv$name)
    df <- clean_columns(df)
    
    # Avoid duplicated output columns when users upload a previous result file
    old_output_cols <- names(df) %in% c("COMFA-OA", "COMFA_OA", "COMFA_O", "CET")
    
    if (any(old_output_cols)) {
      df <- df[, !old_output_cols, drop = FALSE]
    }
    
    need_cols <- setdiff(canonical_names, names(df))
    
    validate(
      need(
        length(need_cols) == 0,
        paste("Missing required column(s):", paste(need_cols, collapse = ", "))
      )
    )
    
    df <- df[, canonical_names, drop = FALSE]
    
    # Standardize sex coding
    df$sex <- tolower(as.character(df$sex))
    df$sex[df$sex %in% c("1", "male", "m")] <- "male"
    df$sex[df$sex %in% c("2", "female", "f")] <- "female"
    
    # Numeric conversion
    num_cols <- setdiff(canonical_names, c("sex", "bodyPosture"))
    df[num_cols] <- lapply(df[num_cols], function(x) suppressWarnings(as.numeric(x)))
    
    # Standardize posture
    df$bodyPosture <- tolower(as.character(df$bodyPosture))
    
    validate(
      need(
        !any(is.na(df[num_cols])),
        "Some numeric inputs became NA after conversion. Please check Ta, Rh, clo, Tmrt, METs, Age, Ws, Height, and Weight."
      )
    )
    
    df
  })
  
  batch_res <- eventReactive(input$run_batch, {
    withProgress(message = "Running COMFA-OA and CET...", value = 0.5, {
      comfa_oa_compute(batch_data())
    })
  })
  
  output$tbl <- renderDT({
    req(batch_res())
    res <- batch_res()
    dt <- datatable(res, options = list(pageLength = 10, scrollX = TRUE))
    DT::formatRound(dt, columns = intersect(c("COMFA_OA", "CET"), names(res)), digits = 2)
  })
  
  output$download <- downloadHandler(
    filename = function() {
      paste0("COMFA_OA_results_", Sys.Date(), ".csv")
    },
    content = function(file) {
      write.csv(batch_res(), file, row.names = FALSE)
    }
  )
  
  output$download_example <- downloadHandler(
    filename = function() {
      "COMFA_OA_example_input.csv"
    },
    content = function(file) {
      example_df <- data.frame(
        "Ta(celsius)" = 25,
        "Rh (%)" = 50,
        "clo" = 0.6,
        "Tmrt (celsius)" = 30,
        "METs (met)" = 1.2,
        "Age (yr)" = 30,
        "Sex (male = 1, female = 2)" = "female",
        "Wind (m/s)" = 0.5,
        "Height (m)" = 1.75,
        "Weight (kg)" = 70,
        "Posture" = "standing",
        check.names = FALSE,
        stringsAsFactors = FALSE
      )
      
      write.csv(example_df, file, row.names = FALSE)
    }
  )
}

shinyApp(ui, server)
