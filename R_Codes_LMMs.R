# ============================================================
# GENERAL SETUP: PACKAGES, DATA AND FOLDERS
# ============================================================


# 1. PACKAGES -------------------------------------------------

library(lme4)
library(lmerTest)
library(emmeans)
library(performance)
library(dplyr)
library(readxl)
library(nortest)
library(ggplot2)
library(tidyr)


# 2. IMPORT DATA ----------------------------------------------

archivo_excel <- file.choose()

datos <- read_excel(archivo_excel)


# 3. CREATE GENERAL FOLDERS -----------------------------------

carpeta_resultados <- file.path(
  dirname(archivo_excel),
  "Resultados_modelos"
)

carpeta_figuras <- file.path(
  carpeta_resultados,
  "Figuras_modelos"
)

dir.create(
  carpeta_resultados,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  carpeta_figuras,
  showWarnings = FALSE,
  recursive = TRUE
)


# 4. PREPARE VARIABLES ----------------------------------------

datos <- datos %>%
  mutate(
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    ),
    Participant = factor(Participant),
    Word = factor(Word),
    Word_Type = factor(Word_Type),
    Lexical_Stress = factor(Lexical_Stress),
    Following_vowel = factor(
      Following_vowel,
      levels = c("a", "e", "i", "o", "u")
    )
  )


# 5. CONTRAST CODING ------------------------------------------

options(
  contrasts = c("contr.sum", "contr.poly")
)


# 6. CHECK DATA -----------------------------------------------

cat("\nGENERAL DATA INFORMATION\n")

cat("Total tokens:", nrow(datos), "\n")
cat("Participants:", n_distinct(datos$Participant), "\n")
cat("Words:", n_distinct(datos$Word), "\n")

cat("\nTOKENS BY DIALECT:\n")
print(count(datos, Dialect))

cat("\nMISSING VALUES BY METRIC:\n")

print(
  sapply(
    datos[, c(
      "CoG",
      "Spectral_SD",
      "Skewness",
      "Kurtosis",
      "Duration",
      "VFdiff",
      "Nasalance"
    )],
    function(x) sum(is.na(x))
  )
)


# 7. SAVE GENERAL DATA ----------------------------------------

save(
  datos,
  archivo_excel,
  carpeta_resultados,
  carpeta_figuras,
  file = file.path(
    carpeta_resultados,
    "General_data.RData"
  )
)


cat("\n============================================\n")
cat("GENERAL SETUP COMPLETED\n")
cat("Data and folders are ready for LMM analyses.\n")
cat("============================================\n")




# ============================================================
# CoG: COMPLETE LMM ANALYSIS
# Andalusian Spanish vs. Santiago Chilean Spanish
# ============================================================
#
# Requires the general setup script to have been executed.
#
# Existing objects:
#   datos
#   carpeta_resultados
#
# Packages are already loaded.
#
# OUTPUT:
#   CoG/
#     CoG_results.csv
#     CoG_workspace.RData
#     Diagnosticos/
#     Post_hoc/
#
# ============================================================


# 1. SETUP AND OUTPUT FOLDERS -------------------------------

carpeta_CoG <- file.path(carpeta_resultados, "CoG")
carpeta_diag_CoG <- file.path(carpeta_CoG, "Diagnosticos")
carpeta_posthoc_CoG <- file.path(carpeta_CoG, "Post_hoc")

invisible(lapply(
  c(carpeta_CoG, carpeta_diag_CoG, carpeta_posthoc_CoG),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))


# 2. DATA PREPARATION ----------------------------------------

datos_CoG <- datos %>%
  filter(!is.na(CoG)) %>%
  droplevels()

datos_CoG_4 <- datos %>%
  filter(
    FollowingVowel_Included == 1,
    !is.na(CoG),
    !is.na(Following_vowel)
  ) %>%
  mutate(
    Following_vowel = factor(
      Following_vowel,
      levels = c("a", "e", "i", "o")
    )
  ) %>%
  droplevels()


# 3. LMM FITTING ---------------------------------------------

ajustar_CoG <- function(formula, data) {
  lmer(
    formula,
    data = data,
    REML = TRUE,
    control = lmerControl(optimizer = "bobyqa")
  )
}

modelo_CoG_1 <- ajustar_CoG(
  CoG ~ Dialect + (1 | Participant) + (1 | Word),
  datos_CoG
)

modelo_CoG_2 <- ajustar_CoG(
  CoG ~ Dialect * Word_Type + (1 | Participant) + (1 | Word),
  datos_CoG
)

modelo_CoG_3 <- ajustar_CoG(
  CoG ~ Dialect * Lexical_Stress + (1 | Participant) + (1 | Word),
  datos_CoG
)

modelo_CoG_4 <- ajustar_CoG(
  CoG ~ Dialect * Following_vowel + (1 | Participant) + (1 | Word),
  datos_CoG_4
)

modelos_CoG <- list(
  "Model 1: Dialect" = modelo_CoG_1,
  "Model 2: Word Type" = modelo_CoG_2,
  "Model 3: Lexical Stress" = modelo_CoG_3,
  "Model 4: Following Vowel" = modelo_CoG_4
)


# 4. MODEL RESULTS EXTRACTION --------------------------------

guardar_CoG <- function(x, modelo, tipo) {
  
  x <- as.data.frame(x)
  
  if (!"Model" %in% names(x)) {
    x$Model <- modelo
  }
  
  x$Metric <- "CoG"
  x$Result_type <- tipo
  
  x %>%
    select(Metric, Model, Result_type, everything())
}


# Type III ANOVA
tabla_anova_CoG <- bind_rows(lapply(names(modelos_CoG), function(nombre) {
  
  resultado <- as.data.frame(
    anova(
      modelos_CoG[[nombre]],
      type = 3,
      ddf = "Satterthwaite"
    )
  )
  
  resultado$Term <- rownames(resultado)
  rownames(resultado) <- NULL
  
  guardar_CoG(resultado, nombre, "Type III ANOVA")
}))


# Fixed effects
tabla_fixed_CoG <- bind_rows(lapply(names(modelos_CoG), function(nombre) {
  
  resultado <- as.data.frame(
    coef(summary(modelos_CoG[[nombre]]))
  )
  
  resultado$Term <- rownames(resultado)
  rownames(resultado) <- NULL
  
  guardar_CoG(resultado, nombre, "Fixed effects")
}))


# Random effects
tabla_random_CoG <- bind_rows(lapply(names(modelos_CoG), function(nombre) {
  
  resultado <- as.data.frame(VarCorr(modelos_CoG[[nombre]]))
  
  guardar_CoG(resultado, nombre, "Random effects")
}))


# Model information
tabla_info_CoG <- bind_rows(lapply(names(modelos_CoG), function(nombre) {
  
  modelo <- modelos_CoG[[nombre]]
  datos_modelo <- model.frame(modelo)
  
  resultado <- data.frame(
    N = nobs(modelo),
    Participants = length(unique(datos_modelo$Participant)),
    Words = length(unique(datos_modelo$Word)),
    AIC = AIC(modelo),
    BIC = BIC(modelo),
    REML = TRUE,
    Residual_SD = sigma(modelo)
  )
  
  guardar_CoG(resultado, nombre, "Model information")
}))


# 5. RESIDUAL DIAGNOSTICS ------------------------------------

tabla_diagnosticos_CoG <- bind_rows(lapply(names(modelos_CoG), function(nombre) {
  
  residuos <- residuals(modelos_CoG[[nombre]])
  
  shapiro <- shapiro.test(residuos)
  lilliefors <- nortest::lillie.test(residuos)
  
  resultado <- data.frame(
    N = length(residuos),
    Shapiro_W = unname(shapiro$statistic),
    Shapiro_p = shapiro$p.value,
    Lilliefors_D = unname(lilliefors$statistic),
    Lilliefors_p = lilliefors$p.value
  )
  
  guardar_CoG(resultado, nombre, "Residual diagnostics")
}))


# 6. DIAGNOSTIC FIGURES --------------------------------------

crear_diagnostico_CoG <- function(modelo, nombre, archivo) {
  
  residuos <- residuals(modelo)
  ajustados <- fitted(modelo)
  residuos_std <- residuos / sigma(modelo)
  escala <- sqrt(abs(residuos_std))
  
  dibujar_paneles <- function() {
    
    par(
      mfrow = c(2, 2),
      mar = c(4.5, 4.5, 3.5, 1),
      oma = c(0, 0, 3, 0)
    )
    
    # Residuals vs fitted
    plot(
      ajustados, residuos,
      pch = 16, cex = 0.65, col = "#4A83B8",
      xlab = "Fitted values",
      ylab = "Residuals",
      main = "Residuals vs fitted"
    )
    
    abline(h = 0, col = "#D96F63", lty = 2, lwd = 1.5)
    lines(lowess(ajustados, residuos), col = "#D96F63", lwd = 2)
    
    # Normal Q-Q
    qqnorm(
      residuos,
      pch = 16, cex = 0.65, col = "#4A83B8",
      main = "Normal Q-Q plot"
    )
    
    qqline(residuos, col = "#D96F63", lwd = 2)
    
    # Histogram
    hist(
      residuos,
      breaks = "FD",
      probability = TRUE,
      col = "#4A83B8",
      border = "white",
      main = "Histogram of residuals",
      xlab = "Residuals"
    )
    
    lines(density(residuos), col = "#D96F63", lwd = 2)
    
    # Scale-location
    plot(
      ajustados, escala,
      pch = 16, cex = 0.65, col = "#4A83B8",
      xlab = "Fitted values",
      ylab = expression(sqrt("|Standardised residuals|")),
      main = "Scale-location"
    )
    
    lines(lowess(ajustados, escala), col = "#D96F63", lwd = 2)
    
    mtext(nombre, outer = TRUE, cex = 1.5, font = 2)
  }
  
  # PNG: 300 dpi
  png(
    paste0(archivo, ".png"),
    width = 3000, height = 2400, res = 300
  )
  dibujar_paneles()
  dev.off()
  
  # TIFF: 600 dpi
  tiff(
    paste0(archivo, ".tiff"),
    width = 6000, height = 4800, res = 600,
    compression = "lzw"
  )
  dibujar_paneles()
  dev.off()
}

for (i in seq_along(modelos_CoG)) {
  crear_diagnostico_CoG(
    modelos_CoG[[i]],
    names(modelos_CoG)[i],
    file.path(carpeta_diag_CoG, paste0("CoG_model", i))
  )
}


# 7. POST HOC ANALYSES ---------------------------------------

# Pairwise comparisons between following vowels
emm_CoG_vowel <- emmeans(
  modelo_CoG_4,
  ~ Following_vowel
)

tabla_emm_CoG <- guardar_CoG(
  summary(emm_CoG_vowel, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "Estimated marginal means"
)

posthoc_CoG_vowel <- pairs(
  emm_CoG_vowel,
  adjust = "holm"
)

tabla_posthoc_CoG <- guardar_CoG(
  summary(posthoc_CoG_vowel, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "Pairwise comparisons (Holm)"
)


# 8. EMM FIGURES ---------------------------------------------

emm_CoG_plot <- emmeans(
  modelo_CoG_4,
  ~ Following_vowel * Dialect
)

emm_CoG_df <- as.data.frame(emm_CoG_plot) %>%
  mutate(
    Following_vowel = factor(
      Following_vowel,
      levels = c("a", "e", "i", "o")
    ),
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    )
  )


# COMMON SETTINGS --------------------------------------------

formas_dialectos_CoG <- c(
  "AND" = 16,
  "STG" = 17
)

dodge_CoG <- position_dodge(width = 0.30)


# FIGURE 1: COLOURS BY FOLLOWING VOWEL ------------------------

colores_vocales_CoG <- c(
  "a" = "#D66F65",
  "e" = "#4A83B8",
  "i" = "#70A889",
  "o" = "#A18AC2"
)

figura_CoG_vocales <- ggplot(
  emm_CoG_df,
  aes(
    x = Following_vowel,
    y = emmean,
    color = Following_vowel,
    shape = Dialect,
    group = interaction(Following_vowel, Dialect)
  )
) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.22,
    linewidth = 1.6,
    position = dodge_CoG,
    lineend = "butt"
  ) +
  geom_point(
    size = 2.8,
    position = dodge_CoG
  ) +
  scale_color_manual(
    values = colores_vocales_CoG
  ) +
  scale_shape_manual(
    values = formas_dialectos_CoG
  ) +
  scale_x_discrete(
    labels = c(
      "a" = "/a/",
      "e" = "/e/",
      "i" = "/i/",
      "o" = "/o/"
    )
  ) +
  labs(
    x = "Following vowel",
    y = "CoG (Hz)",
    color = "Following vowel",
    shape = "Dialect"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    axis.line = element_line(linewidth = 1.1),
    axis.ticks = element_line(linewidth = 1),
    legend.position = "right"
  )


# FIGURE 2: COLOURS BY DIALECT -------------------------------

colores_dialectos_CoG <- c(
  "AND" = "#4A83B8",
  "STG" = "#D66F65"
)

figura_CoG_dialectos <- ggplot(
  emm_CoG_df,
  aes(
    x = Following_vowel,
    y = emmean,
    color = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  geom_line(
    linewidth = 1.8,
    position = dodge_CoG
  ) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.12,
    linewidth = 1.5,
    position = dodge_CoG,
    lineend = "butt"
  ) +
  geom_point(
    size = 4,
    position = dodge_CoG
  ) +
  scale_color_manual(
    values = colores_dialectos_CoG
  ) +
  scale_shape_manual(
    values = formas_dialectos_CoG
  ) +
  scale_x_discrete(
    labels = c(
      "a" = "/a/",
      "e" = "/e/",
      "i" = "/i/",
      "o" = "/o/"
    )
  ) +
  labs(
    x = "Following vowel",
    y = "CoG (Hz)",
    color = "Dialect",
    shape = "Dialect"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    axis.line = element_line(linewidth = 1.1),
    axis.ticks = element_line(linewidth = 1),
    legend.position = "right"
  )


# DISPLAY FIGURES --------------------------------------------

print(figura_CoG_vocales)
print(figura_CoG_dialectos)


# SAVE FIGURE 1: COLOURS BY VOWEL ----------------------------

ggsave(
  file.path(
    carpeta_posthoc_CoG,
    "CoG_model4_Following_vowel_colours.png"
  ),
  figura_CoG_vocales,
  width = 8, height = 6, dpi = 300
)

ggsave(
  file.path(
    carpeta_posthoc_CoG,
    "CoG_model4_Following_vowel_colours.tiff"
  ),
  figura_CoG_vocales,
  width = 8, height = 6, dpi = 600,
  compression = "lzw"
)


# SAVE FIGURE 2: COLOURS BY DIALECT --------------------------

ggsave(
  file.path(
    carpeta_posthoc_CoG,
    "CoG_model4_Following_vowel_dialect.png"
  ),
  figura_CoG_dialectos,
  width = 8, height = 6, dpi = 300
)

ggsave(
  file.path(
    carpeta_posthoc_CoG,
    "CoG_model4_Following_vowel_dialect.tiff"
  ),
  figura_CoG_dialectos,
  width = 8, height = 6, dpi = 600,
  compression = "lzw"
)


# 9. SAVE RESULTS --------------------------------------------

tabla_resultados_CoG <- bind_rows(
  tabla_info_CoG,
  tabla_anova_CoG,
  tabla_fixed_CoG,
  tabla_random_CoG,
  tabla_diagnosticos_CoG,
  tabla_emm_CoG,
  tabla_posthoc_CoG
)

write.csv(
  tabla_resultados_CoG,
  file.path(carpeta_CoG, "CoG_results.csv"),
  row.names = FALSE,
  na = ""
)


# 10. SAVE WORKSPACE -----------------------------------------

save(
  datos_CoG,
  datos_CoG_4,
  modelo_CoG_1,
  modelo_CoG_2,
  modelo_CoG_3,
  modelo_CoG_4,
  modelos_CoG,
  tabla_resultados_CoG,
  tabla_anova_CoG,
  tabla_fixed_CoG,
  tabla_random_CoG,
  tabla_info_CoG,
  tabla_diagnosticos_CoG,
  tabla_emm_CoG,
  tabla_posthoc_CoG,
  emm_CoG_plot,
  figura_CoG_vocales,
  figura_CoG_dialectos,
  file = file.path(carpeta_CoG, "CoG_workspace.RData")
)


# 11. COMPLETION MESSAGE -------------------------------------

cat("\n============================================\n")
cat("CoG ANALYSIS COMPLETED\n")
cat("Results:", carpeta_CoG, "\n")
cat("Diagnostics: 4 figures (PNG and TIFF)\n")
cat("Post hoc: 2 EMM figures by following vowel and dialect\n")
cat("CSV and workspace saved.\n")
cat("============================================\n")


# ============================================================
# LINEAR MIXED-EFFECTS MODELS: SPECTRAL SD
# Andalusian Spanish vs. Santiago Chilean Spanish
# ============================================================
#
# Requires objects from the general script:
#   datos
#   carpeta_resultados
#
# Packages must already be loaded.
#
# OUTPUT:
#   Spectral_SD/
#     Spectral_SD_results.csv
#     Spectral_SD_workspace.RData
#     Diagnosticos/
#     Post_hoc/
#
# ============================================================


# 1. SETUP AND OUTPUT FOLDERS -------------------------------

carpeta_SD <- file.path(carpeta_resultados, "Spectral_SD")
carpeta_diagnosticos_SD <- file.path(carpeta_SD, "Diagnosticos")
carpeta_posthoc_SD <- file.path(carpeta_SD, "Post_hoc")

invisible(lapply(
  c(carpeta_SD, carpeta_diagnosticos_SD, carpeta_posthoc_SD),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))

options(contrasts = c("contr.sum", "contr.poly"))


# 2. DATA PREPARATION ----------------------------------------

datos_SD <- datos %>%
  filter(!is.na(Spectral_SD)) %>%
  droplevels()

datos_SD_4 <- datos_SD %>%
  filter(
    FollowingVowel_Included == 1,
    !is.na(Following_vowel)
  ) %>%
  droplevels()


# 3. LMM FITTING ---------------------------------------------

control_modelo <- lmerControl(optimizer = "bobyqa")

ajustar_modelo_SD <- function(formula, data) {
  lmer(
    formula,
    data = data,
    REML = TRUE,
    control = control_modelo
  )
}

modelos_SD <- list(
  
  "Model 1: Dialect" = ajustar_modelo_SD(
    Spectral_SD ~ Dialect +
      (1 | Participant) +
      (1 | Word),
    datos_SD
  ),
  
  "Model 2: Word Type" = ajustar_modelo_SD(
    Spectral_SD ~ Dialect * Word_Type +
      (1 | Participant) +
      (1 | Word),
    datos_SD
  ),
  
  "Model 3: Lexical Stress" = ajustar_modelo_SD(
    Spectral_SD ~ Dialect * Lexical_Stress +
      (1 | Participant) +
      (1 | Word),
    datos_SD
  ),
  
  "Model 4: Following Vowel" = ajustar_modelo_SD(
    Spectral_SD ~ Dialect * Following_vowel +
      (1 | Participant) +
      (1 | Word),
    datos_SD_4
  )
)

modelo_SD_1 <- modelos_SD[[1]]
modelo_SD_2 <- modelos_SD[[2]]
modelo_SD_3 <- modelos_SD[[3]]
modelo_SD_4 <- modelos_SD[[4]]


# 4. MODEL RESULTS EXTRACTION --------------------------------

guardar_SD <- function(x, modelo, tipo) {
  
  x <- as.data.frame(x)
  
  if (!"Model" %in% names(x)) {
    x$Model <- modelo
  }
  
  x$Metric <- "Spectral SD"
  x$Result_type <- tipo
  
  x %>%
    select(Metric, Model, Result_type, everything())
}

# Fixed effects
tabla_fixed_SD <- bind_rows(lapply(names(modelos_SD), function(nombre) {
  
  resultado <- as.data.frame(
    coef(summary(modelos_SD[[nombre]]))
  )
  
  resultado$Term <- rownames(resultado)
  rownames(resultado) <- NULL
  
  guardar_SD(resultado, nombre, "Fixed effects")
}))

# Type III ANOVA
tabla_anova_SD <- bind_rows(lapply(names(modelos_SD), function(nombre) {
  
  resultado <- as.data.frame(
    anova(
      modelos_SD[[nombre]],
      type = 3,
      ddf = "Satterthwaite"
    )
  )
  
  resultado$Term <- rownames(resultado)
  rownames(resultado) <- NULL
  
  guardar_SD(resultado, nombre, "Type III ANOVA")
}))

# Model information
tabla_info_SD <- bind_rows(lapply(names(modelos_SD), function(nombre) {
  
  modelo <- modelos_SD[[nombre]]
  datos_modelo <- model.frame(modelo)
  
  resultado <- data.frame(
    N = nobs(modelo),
    Participants = n_distinct(datos_modelo$Participant),
    Words = n_distinct(datos_modelo$Word),
    AIC = AIC(modelo),
    BIC = BIC(modelo),
    REML = TRUE,
    LogLik = as.numeric(logLik(modelo)),
    Residual_SD = sigma(modelo)
  )
  
  guardar_SD(resultado, nombre, "Model information")
}))


# 5. RANDOM EFFECTS ------------------------------------------

tabla_random_SD <- bind_rows(lapply(names(modelos_SD), function(nombre) {
  
  varianzas <- as.data.frame(
    VarCorr(modelos_SD[[nombre]])
  )
  
  resultado <- data.frame(
    Participant_SD = varianzas$sdcor[
      varianzas$grp == "Participant"
    ][1],
    Word_SD = varianzas$sdcor[
      varianzas$grp == "Word"
    ][1],
    Residual_SD = sigma(modelos_SD[[nombre]])
  )
  
  guardar_SD(resultado, nombre, "Random effects")
}))


# 6. RESIDUAL DIAGNOSTICS ------------------------------------

tabla_diagnosticos_SD <- bind_rows(lapply(names(modelos_SD), function(nombre) {
  
  residuos <- residuals(modelos_SD[[nombre]])
  
  shapiro <- shapiro.test(residuos)
  lilliefors <- nortest::lillie.test(residuos)
  
  resultado <- data.frame(
    N = length(residuos),
    Shapiro_W = unname(shapiro$statistic),
    Shapiro_p = shapiro$p.value,
    Lilliefors_D = unname(lilliefors$statistic),
    Lilliefors_p = lilliefors$p.value
  )
  
  guardar_SD(resultado, nombre, "Residual diagnostics")
}))


# 7. DIAGNOSTIC FIGURES --------------------------------------

crear_diagnostico_SD <- function(modelo, nombre, archivo) {
  
  residuos <- residuals(modelo)
  ajustados <- fitted(modelo)
  
  residuos_std <- residuos / sigma(modelo)
  escala <- sqrt(abs(residuos_std))
  
  dibujar_paneles <- function() {
    
    par(
      mfrow = c(2, 2),
      mar = c(4.5, 4.5, 3.5, 1),
      oma = c(0, 0, 3, 0)
    )
    
    # Residuals vs fitted
    plot(
      ajustados,
      residuos,
      pch = 16,
      cex = 0.65,
      col = "#4A83B8",
      xlab = "Fitted values",
      ylab = "Residuals",
      main = "Residuals vs Fitted"
    )
    
    abline(
      h = 0,
      col = "#D66F65",
      lty = 2,
      lwd = 1.5
    )
    
    lines(
      lowess(ajustados, residuos),
      col = "#D66F65",
      lwd = 2
    )
    
    # Normal Q-Q
    qqnorm(
      residuos,
      pch = 16,
      cex = 0.65,
      col = "#4A83B8",
      main = "Normal Q-Q"
    )
    
    qqline(
      residuos,
      col = "#D66F65",
      lwd = 2
    )
    
    # Histogram of residuals
    hist(
      residuos,
      probability = TRUE,
      col = "#4A83B8",
      border = "white",
      main = "Histogram of Residuals",
      xlab = "Residuals"
    )
    
    lines(
      density(residuos),
      col = "#D66F65",
      lwd = 2
    )
    
    # Scale-location
    plot(
      ajustados,
      escala,
      pch = 16,
      cex = 0.65,
      col = "#4A83B8",
      xlab = "Fitted values",
      ylab = expression(sqrt("|Standardized residuals|")),
      main = "Scale-Location"
    )
    
    lines(
      lowess(ajustados, escala),
      col = "#D66F65",
      lwd = 2
    )
    
    mtext(
      nombre,
      outer = TRUE,
      cex = 1.3,
      font = 2
    )
  }
  
  # PNG: 300 dpi
  png(
    paste0(archivo, ".png"),
    width = 3000,
    height = 2400,
    res = 300
  )
  
  dibujar_paneles()
  dev.off()
  
  # TIFF: 600 dpi
  tiff(
    paste0(archivo, ".tiff"),
    width = 6000,
    height = 4800,
    res = 600,
    compression = "lzw"
  )
  
  dibujar_paneles()
  dev.off()
}

for (nombre in names(modelos_SD)) {
  
  nombre_archivo <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    nombre
  )
  
  crear_diagnostico_SD(
    modelo = modelos_SD[[nombre]],
    nombre = nombre,
    archivo = file.path(
      carpeta_diagnosticos_SD,
      paste0("Spectral_SD_", nombre_archivo)
    )
  )
}


# 8. POST HOC ANALYSES ---------------------------------------

# Dialect comparisons within each vowel
emm_dialect_SD <- emmeans(
  modelo_SD_4,
  ~ Dialect | Following_vowel
)

posthoc_dialect_SD <- pairs(
  emm_dialect_SD,
  adjust = "holm"
)

# Vowel comparisons within each dialect
emm_vowel_SD <- emmeans(
  modelo_SD_4,
  ~ Following_vowel | Dialect
)

posthoc_vowel_SD <- pairs(
  emm_vowel_SD,
  adjust = "holm"
)

# Vowel comparisons averaged across dialects
emm_vowel_average_SD <- emmeans(
  modelo_SD_4,
  ~ Following_vowel
)

posthoc_vowel_average_SD <- pairs(
  emm_vowel_average_SD,
  adjust = "holm"
)

# EMMs by vowel and dialect
emm_SD_dialect_vowel <- emmeans(
  modelo_SD_4,
  ~ Following_vowel * Dialect
)

cat("\nPOST HOC: DIALECT WITHIN EACH VOWEL\n")
print(posthoc_dialect_SD)

cat("\nPOST HOC: VOWEL WITHIN EACH DIALECT\n")
print(posthoc_vowel_SD)

cat("\nPOST HOC: VOWEL AVERAGED ACROSS DIALECTS\n")
print(posthoc_vowel_average_SD)

# Export post hoc results
tabla_emm_SD <- guardar_SD(
  summary(emm_SD_dialect_vowel, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "EMMs by vowel and dialect"
)

tabla_posthoc_dialect_SD <- guardar_SD(
  summary(posthoc_dialect_SD, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "Dialect comparisons within vowel (Holm)"
)

tabla_posthoc_vowel_SD <- guardar_SD(
  summary(posthoc_vowel_SD, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "Vowel comparisons within dialect (Holm)"
)

tabla_posthoc_vowel_average_SD <- guardar_SD(
  summary(posthoc_vowel_average_SD, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "Vowel comparisons averaged across dialects (Holm)"
)


# 9. EMM FIGURES ---------------------------------------------

tabla_emm_SD_plot <- as.data.frame(emm_SD_dialect_vowel) %>%
  mutate(
    Following_vowel = factor(
      Following_vowel,
      levels = c("a", "e", "i", "o")
    ),
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    )
  )

figura_posthoc_SD <- ggplot(
  tabla_emm_SD_plot,
  aes(
    x = Following_vowel,
    y = emmean,
    colour = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  
  geom_line(
    linewidth = 0.8
  ) +
  
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.10,
    linewidth = 1.2,
    lineend = "butt"
  ) +
  
  geom_point(
    size = 2.8
  ) +
  
  scale_colour_manual(
    values = c(
      "AND" = "#4A83B8",
      "STG" = "#D66F65"
    )
  ) +
  
  scale_shape_manual(
    values = c(
      "AND" = 16,
      "STG" = 17
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      "a" = "/a/",
      "e" = "/e/",
      "i" = "/i/",
      "o" = "/o/"
    )
  ) +
  
  coord_cartesian(
    ylim = c(2700, 3200)
  ) +
  
  labs(
    x = "Following vowel",
    y = "spectral SD (Hz)",
    colour = "Dialect",
    shape = "Dialect"
  ) +
  
  theme_classic() +
  
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),
    legend.position = "right"
  )

print(figura_posthoc_SD)

# PNG: 300 dpi
ggsave(
  file.path(
    carpeta_posthoc_SD,
    "Spectral_SD_model4_Following_vowel.png"
  ),
  figura_posthoc_SD,
  width = 6,
  height = 5,
  dpi = 300,
  bg = "white"
)

# TIFF: 600 dpi
ggsave(
  file.path(
    carpeta_posthoc_SD,
    "Spectral_SD_model4_Following_vowel.tiff"
  ),
  figura_posthoc_SD,
  width = 6,
  height = 5,
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# 10. SAVE RESULTS AND WORKSPACE -----------------------------

resultados_SD <- bind_rows(
  tabla_info_SD,
  tabla_anova_SD,
  tabla_fixed_SD,
  tabla_random_SD,
  tabla_diagnosticos_SD,
  tabla_emm_SD,
  tabla_posthoc_dialect_SD,
  tabla_posthoc_vowel_SD,
  tabla_posthoc_vowel_average_SD
)

write.csv(
  resultados_SD,
  file.path(carpeta_SD, "Spectral_SD_results.csv"),
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)

save(
  datos_SD,
  datos_SD_4,
  modelo_SD_1,
  modelo_SD_2,
  modelo_SD_3,
  modelo_SD_4,
  modelos_SD,
  tabla_info_SD,
  tabla_anova_SD,
  tabla_fixed_SD,
  tabla_random_SD,
  tabla_diagnosticos_SD,
  emm_dialect_SD,
  posthoc_dialect_SD,
  emm_vowel_SD,
  posthoc_vowel_SD,
  emm_vowel_average_SD,
  posthoc_vowel_average_SD,
  emm_SD_dialect_vowel,
  tabla_emm_SD,
  tabla_posthoc_dialect_SD,
  tabla_posthoc_vowel_SD,
  tabla_posthoc_vowel_average_SD,
  figura_posthoc_SD,
  resultados_SD,
  file = file.path(carpeta_SD, "Spectral_SD_workspace.RData")
)

cat("\n============================================\n")
cat("SPECTRAL SD ANALYSIS COMPLETED\n")
cat("Results:", carpeta_SD, "\n")
cat("Diagnostics:", carpeta_diagnosticos_SD, "\n")
cat("Post hoc figures:", carpeta_posthoc_SD, "\n")
cat("CSV and workspace saved.\n")
cat("============================================\n")


# ============================================================
# LINEAR MIXED-EFFECTS MODELS: SKEWNESS
# Andalusian Spanish vs. Santiago Chilean Spanish
# ============================================================
#
# Requires objects from the general script:
#   datos
#   carpeta_resultados
#
# Packages must already be loaded.
#
# OUTPUT:
#   Skewness/
#     Skewness_results.csv
#     Skewness_workspace.RData
#     Diagnosticos/
#     Post_hoc/
#
# ============================================================


# 1. SETUP AND OUTPUT FOLDERS -------------------------------

carpeta_Skewness <- file.path(carpeta_resultados, "Skewness")

carpeta_diagnosticos_Skewness <- file.path(
  carpeta_Skewness, "Diagnosticos"
)

carpeta_posthoc_Skewness <- file.path(
  carpeta_Skewness, "Post_hoc"
)

invisible(lapply(
  c(
    carpeta_Skewness,
    carpeta_diagnosticos_Skewness,
    carpeta_posthoc_Skewness
  ),
  dir.create,
  recursive = TRUE,
  showWarnings = FALSE
))

options(contrasts = c("contr.sum", "contr.poly"))


# 2. DATA PREPARATION ----------------------------------------

datos_Skewness <- datos %>%
  filter(!is.na(Skewness)) %>%
  droplevels()

datos_Skewness_4 <- datos_Skewness %>%
  filter(
    FollowingVowel_Included == 1,
    !is.na(Following_vowel)
  ) %>%
  droplevels()


# 3. LMM FITTING ---------------------------------------------

control_modelo <- lmerControl(optimizer = "bobyqa")

ajustar_modelo_Skewness <- function(formula, data) {
  lmer(
    formula,
    data = data,
    REML = TRUE,
    control = control_modelo
  )
}

modelos_Skewness <- list(
  
  "Model 1: Dialect" = ajustar_modelo_Skewness(
    Skewness ~ Dialect +
      (1 | Participant) +
      (1 | Word),
    datos_Skewness
  ),
  
  "Model 2: Word Type" = ajustar_modelo_Skewness(
    Skewness ~ Dialect * Word_Type +
      (1 | Participant) +
      (1 | Word),
    datos_Skewness
  ),
  
  "Model 3: Lexical Stress" = ajustar_modelo_Skewness(
    Skewness ~ Dialect * Lexical_Stress +
      (1 | Participant) +
      (1 | Word),
    datos_Skewness
  ),
  
  "Model 4: Following Vowel" = ajustar_modelo_Skewness(
    Skewness ~ Dialect * Following_vowel +
      (1 | Participant) +
      (1 | Word),
    datos_Skewness_4
  )
)

modelo_Skewness_1 <- modelos_Skewness[[1]]
modelo_Skewness_2 <- modelos_Skewness[[2]]
modelo_Skewness_3 <- modelos_Skewness[[3]]
modelo_Skewness_4 <- modelos_Skewness[[4]]


# 4. MODEL RESULTS EXTRACTION --------------------------------

guardar_Skewness <- function(x, modelo, tipo) {
  
  x <- as.data.frame(x)
  
  if (!"Model" %in% names(x)) {
    x$Model <- modelo
  }
  
  x$Metric <- "Skewness"
  x$Result_type <- tipo
  
  x %>%
    select(Metric, Model, Result_type, everything())
}


# Fixed effects
tabla_fixed_Skewness <- bind_rows(
  lapply(names(modelos_Skewness), function(nombre) {
    
    resultado <- as.data.frame(
      coef(summary(modelos_Skewness[[nombre]]))
    )
    
    resultado$Term <- rownames(resultado)
    rownames(resultado) <- NULL
    
    guardar_Skewness(
      resultado, nombre, "Fixed effects"
    )
  })
)


# Type III ANOVA
tabla_anova_Skewness <- bind_rows(
  lapply(names(modelos_Skewness), function(nombre) {
    
    resultado <- as.data.frame(
      anova(
        modelos_Skewness[[nombre]],
        type = 3,
        ddf = "Satterthwaite"
      )
    )
    
    resultado$Term <- rownames(resultado)
    rownames(resultado) <- NULL
    
    guardar_Skewness(
      resultado, nombre, "Type III ANOVA"
    )
  })
)


# Model information
tabla_info_Skewness <- bind_rows(
  lapply(names(modelos_Skewness), function(nombre) {
    
    modelo <- modelos_Skewness[[nombre]]
    datos_modelo <- model.frame(modelo)
    
    resultado <- data.frame(
      N = nobs(modelo),
      Participants = dplyr::n_distinct(datos_modelo$Participant),
      Words = dplyr::n_distinct(datos_modelo$Word),
      AIC = AIC(modelo),
      BIC = BIC(modelo),
      REML = TRUE,
      LogLik = as.numeric(logLik(modelo)),
      Residual_SD = sigma(modelo)
    )
    
    guardar_Skewness(
      resultado, nombre, "Model information"
    )
  })
)


# 5. RANDOM EFFECTS ------------------------------------------

tabla_random_Skewness <- bind_rows(
  lapply(names(modelos_Skewness), function(nombre) {
    
    varianzas <- as.data.frame(
      VarCorr(modelos_Skewness[[nombre]])
    )
    
    resultado <- data.frame(
      Participant_SD = varianzas$sdcor[
        varianzas$grp == "Participant"
      ][1],
      Word_SD = varianzas$sdcor[
        varianzas$grp == "Word"
      ][1],
      Residual_SD = sigma(modelos_Skewness[[nombre]])
    )
    
    guardar_Skewness(
      resultado, nombre, "Random effects"
    )
  })
)


# 6. RESIDUAL DIAGNOSTICS ------------------------------------

tabla_diagnosticos_Skewness <- bind_rows(
  lapply(names(modelos_Skewness), function(nombre) {
    
    residuos <- residuals(modelos_Skewness[[nombre]])
    
    test_shapiro <- shapiro.test(residuos)
    test_lillie <- nortest::lillie.test(residuos)
    
    resultado <- data.frame(
      N = length(residuos),
      Shapiro_W = unname(test_shapiro$statistic),
      Shapiro_p = test_shapiro$p.value,
      Lilliefors_D = unname(test_lillie$statistic),
      Lilliefors_p = test_lillie$p.value
    )
    
    guardar_Skewness(
      resultado, nombre, "Residual diagnostics"
    )
  })
)


# 7. DIAGNOSTIC FIGURES --------------------------------------

crear_diagnostico_Skewness <- function(modelo, nombre, archivo) {
  
  diagnosticos_df <- data.frame(
    Fitted = fitted(modelo),
    Residuals = residuals(modelo)
  )
  
  diagnosticos_df$Standardized <- as.numeric(
    scale(diagnosticos_df$Residuals)
  )
  
  # Residuals vs fitted
  p1 <- ggplot(
    diagnosticos_df,
    aes(x = Fitted, y = Residuals)
  ) +
    geom_point(
      color = "#4A83B8",
      alpha = 0.6
    ) +
    geom_hline(
      yintercept = 0,
      color = "#D66F65",
      linewidth = 0.8
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      color = "#D66F65"
    ) +
    labs(
      title = "Residuals vs Fitted",
      x = "Fitted values",
      y = "Residuals"
    ) +
    theme_classic()
  
  
  # Normal Q-Q
  p2 <- ggplot(
    diagnosticos_df,
    aes(sample = Residuals)
  ) +
    stat_qq(
      color = "#4A83B8",
      alpha = 0.6
    ) +
    stat_qq_line(
      color = "#D66F65",
      linewidth = 0.8
    ) +
    labs(
      title = "Normal Q-Q",
      x = "Theoretical quantiles",
      y = "Sample quantiles"
    ) +
    theme_classic()
  
  
  # Histogram and density
  p3 <- ggplot(
    diagnosticos_df,
    aes(x = Residuals)
  ) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 30,
      fill = "#4A83B8",
      color = "white",
      alpha = 0.75
    ) +
    geom_density(
      color = "#D66F65",
      linewidth = 0.9
    ) +
    labs(
      title = "Histogram of Residuals",
      x = "Residuals",
      y = "Density"
    ) +
    theme_classic()
  
  
  # Scale-location
  p4 <- ggplot(
    diagnosticos_df,
    aes(
      x = Fitted,
      y = sqrt(abs(Standardized))
    )
  ) +
    geom_point(
      color = "#4A83B8",
      alpha = 0.6
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      color = "#D66F65"
    ) +
    labs(
      title = "Scale-Location",
      x = "Fitted values",
      y = expression(sqrt("|Standardized residuals|"))
    ) +
    theme_classic()
  
  
  # Combine four panels
  figura_diagnosticos <- gridExtra::arrangeGrob(
    p1, p2, p3, p4,
    ncol = 2,
    nrow = 2,
    top = nombre
  )
  
  
  # PNG: 300 dpi
  ggsave(
    paste0(archivo, ".png"),
    figura_diagnosticos,
    width = 10,
    height = 8,
    dpi = 300,
    bg = "white"
  )
  
  # TIFF: 600 dpi
  ggsave(
    paste0(archivo, ".tiff"),
    figura_diagnosticos,
    width = 10,
    height = 8,
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  figura_diagnosticos
}


figuras_diagnosticos_Skewness <- setNames(
  lapply(names(modelos_Skewness), function(nombre) {
    
    nombre_archivo <- gsub(
      "[^A-Za-z0-9]+",
      "_",
      nombre
    )
    
    crear_diagnostico_Skewness(
      modelo = modelos_Skewness[[nombre]],
      nombre = nombre,
      archivo = file.path(
        carpeta_diagnosticos_Skewness,
        paste0("Skewness_", nombre_archivo)
      )
    )
  }),
  names(modelos_Skewness)
)


# 8. POST HOC ANALYSES ---------------------------------------

# EMMs for following vowel averaged across dialects
emm_Skewness_vowel <- emmeans(
  modelo_Skewness_4,
  ~ Following_vowel
)

# Pairwise vowel comparisons with Holm correction
posthoc_Skewness_vowel <- pairs(
  emm_Skewness_vowel,
  adjust = "holm"
)

# EMMs by following vowel and dialect for the figures
emm_Skewness_dialect_vowel <- emmeans(
  modelo_Skewness_4,
  ~ Following_vowel * Dialect
)


# Export post hoc results
tabla_emm_Skewness <- guardar_Skewness(
  summary(emm_Skewness_vowel, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "Estimated marginal means"
)

tabla_posthoc_Skewness <- guardar_Skewness(
  summary(posthoc_Skewness_vowel, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "Vowel comparisons averaged across dialects (Holm)"
)

tabla_emm_figura_Skewness <- guardar_Skewness(
  summary(emm_Skewness_dialect_vowel, infer = c(TRUE, TRUE)),
  "Model 4: Following Vowel",
  "EMMs by vowel and dialect"
)


# 9. EMM FIGURES ---------------------------------------------

tabla_emm_Skewness_plot <- as.data.frame(
  emm_Skewness_dialect_vowel
) %>%
  mutate(
    Following_vowel = factor(
      Following_vowel,
      levels = c("a", "e", "i", "o")
    ),
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    )
  )


# COMMON SETTINGS --------------------------------------------

formas_dialecto_Skewness <- c(
  "AND" = 16,
  "STG" = 17
)

dodge_Skewness <- position_dodge(width = 0.30)


# FIGURE 1: COLOURS BY FOLLOWING VOWEL ------------------------

colores_vocales_Skewness <- c(
  "a" = "#D66F65",
  "e" = "#4A83B8",
  "i" = "#70A889",
  "o" = "#A18AC2"
)

figura_posthoc_Skewness <- ggplot(
  tabla_emm_Skewness_plot,
  aes(
    x = Following_vowel,
    y = emmean,
    color = Following_vowel,
    shape = Dialect,
    group = interaction(Following_vowel, Dialect)
  )
) +
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.22,
    linewidth = 1.8,
    position = dodge_Skewness,
    lineend = "butt"
  ) +
  geom_point(
    size = 4,
    position = dodge_Skewness
  ) +
  scale_color_manual(
    values = colores_vocales_Skewness
  ) +
  scale_shape_manual(
    values = formas_dialecto_Skewness
  ) +
  scale_x_discrete(
    labels = c(
      "a" = "/a/",
      "e" = "/e/",
      "i" = "/i/",
      "o" = "/o/"
    )
  ) +
  labs(
    x = "Following vowel",
    y = "Skewness",
    color = "Following vowel",
    shape = "Dialect"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    axis.line = element_line(linewidth = 1.1),
    axis.ticks = element_line(linewidth = 1),
    legend.position = "right"
  )


# FIGURE 2: COLOURS BY DIALECT -------------------------------

colores_dialectos_Skewness <- c(
  "AND" = "#4A83B8",
  "STG" = "#D66F65"
)

figura_Skewness_dialectos <- ggplot(
  tabla_emm_Skewness_plot,
  aes(
    x = Following_vowel,
    y = emmean,
    color = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  geom_line(
    linewidth = 1.8,
    position = dodge_Skewness
  ) +
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.12,
    linewidth = 1.5,
    position = dodge_Skewness,
    lineend = "butt"
  ) +
  geom_point(
    size = 4,
    position = dodge_Skewness
  ) +
  scale_color_manual(
    values = colores_dialectos_Skewness
  ) +
  scale_shape_manual(
    values = formas_dialecto_Skewness
  ) +
  scale_x_discrete(
    labels = c(
      "a" = "/a/",
      "e" = "/e/",
      "i" = "/i/",
      "o" = "/o/"
    )
  ) +
  labs(
    x = "Following vowel",
    y = "Skewness",
    color = "Dialect",
    shape = "Dialect"
  ) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    axis.line = element_line(linewidth = 1.1),
    axis.ticks = element_line(linewidth = 1),
    legend.position = "right"
  )


# DISPLAY FIGURES --------------------------------------------

print(figura_posthoc_Skewness)
print(figura_Skewness_dialectos)


# SAVE FIGURE 1: COLOURS BY VOWEL ----------------------------

ggsave(
  file.path(
    carpeta_posthoc_Skewness,
    "Skewness_model4_Following_vowel_colours.png"
  ),
  figura_posthoc_Skewness,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(
    carpeta_posthoc_Skewness,
    "Skewness_model4_Following_vowel_colours.tiff"
  ),
  figura_posthoc_Skewness,
  width = 8,
  height = 6,
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# SAVE FIGURE 2: COLOURS BY DIALECT --------------------------

ggsave(
  file.path(
    carpeta_posthoc_Skewness,
    "Skewness_model4_Following_vowel_dialect.png"
  ),
  figura_Skewness_dialectos,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(
    carpeta_posthoc_Skewness,
    "Skewness_model4_Following_vowel_dialect.tiff"
  ),
  figura_Skewness_dialectos,
  width = 8,
  height = 6,
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# 10. SAVE RESULTS -------------------------------------------

tabla_resultados_Skewness <- bind_rows(
  tabla_info_Skewness,
  tabla_anova_Skewness,
  tabla_fixed_Skewness,
  tabla_random_Skewness,
  tabla_diagnosticos_Skewness,
  tabla_emm_Skewness,
  tabla_posthoc_Skewness,
  tabla_emm_figura_Skewness
)

write.csv(
  tabla_resultados_Skewness,
  file.path(
    carpeta_Skewness,
    "Skewness_results.csv"
  ),
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)


# 11. SAVE WORKSPACE -----------------------------------------

save(
  datos_Skewness,
  datos_Skewness_4,
  modelo_Skewness_1,
  modelo_Skewness_2,
  modelo_Skewness_3,
  modelo_Skewness_4,
  modelos_Skewness,
  tabla_info_Skewness,
  tabla_anova_Skewness,
  tabla_fixed_Skewness,
  tabla_random_Skewness,
  tabla_diagnosticos_Skewness,
  emm_Skewness_vowel,
  posthoc_Skewness_vowel,
  emm_Skewness_dialect_vowel,
  tabla_emm_Skewness,
  tabla_posthoc_Skewness,
  tabla_emm_figura_Skewness,
  tabla_emm_Skewness_plot,
  figura_posthoc_Skewness,
  figura_Skewness_dialectos,
  figuras_diagnosticos_Skewness,
  tabla_resultados_Skewness,
  file = file.path(
    carpeta_Skewness,
    "Skewness_workspace.RData"
  )
)


# 12. COMPLETION MESSAGE -------------------------------------

cat("\n============================================\n")
cat("SKEWNESS ANALYSIS COMPLETED\n")
cat("Results:", carpeta_Skewness, "\n")
cat("Diagnostics:", carpeta_diagnosticos_Skewness, "\n")
cat("Post hoc figures:", carpeta_posthoc_Skewness, "\n")
cat("Two EMM figures saved: vowel colours and dialect colours.\n")
cat("CSV and workspace saved.\n")
cat("============================================\n")



# ============================================================
# LINEAR MIXED-EFFECTS MODELS: KURTOSIS
# Andalusian Spanish vs. Santiago Chilean Spanish
# ============================================================

# Requires:
#   datos
#   carpeta_resultados
#
# Packages:
#   dplyr, lme4, lmerTest, emmeans, nortest,
#   ggplot2, patchwork
#
# ============================================================


# ============================================================
# 1. SETUP AND OUTPUT FOLDERS
# ============================================================

carpeta_Kurtosis <- file.path(
  carpeta_resultados,
  "Kurtosis"
)

carpeta_diagnosticos_Kurtosis <- file.path(
  carpeta_Kurtosis,
  "Diagnosticos"
)

carpeta_posthoc_Kurtosis <- file.path(
  carpeta_Kurtosis,
  "Post_hoc"
)

dir.create(
  carpeta_Kurtosis,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  carpeta_diagnosticos_Kurtosis,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  carpeta_posthoc_Kurtosis,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. DATA PREPARATION
# ============================================================

datos_Kurtosis <- datos %>%
  filter(!is.na(Kurtosis)) %>%
  droplevels()

datos_Kurtosis_4 <- datos_Kurtosis %>%
  filter(
    FollowingVowel_Included == 1,
    !is.na(Following_vowel)
  ) %>%
  droplevels()


# ============================================================
# 3. LMM FITTING
# ============================================================

ajuste_Kurtosis <- lmerControl(
  optimizer = "bobyqa"
)


# Model 1: Dialect

modelo_Kurtosis_1 <- lmer(
  Kurtosis ~ Dialect +
    (1 | Participant) +
    (1 | Word),
  data = datos_Kurtosis,
  REML = TRUE,
  control = ajuste_Kurtosis
)


# Model 2: Dialect × Word Type

modelo_Kurtosis_2 <- lmer(
  Kurtosis ~ Dialect * Word_Type +
    (1 | Participant) +
    (1 | Word),
  data = datos_Kurtosis,
  REML = TRUE,
  control = ajuste_Kurtosis
)


# Model 3: Dialect × Lexical Stress

modelo_Kurtosis_3 <- lmer(
  Kurtosis ~ Dialect * Lexical_Stress +
    (1 | Participant) +
    (1 | Word),
  data = datos_Kurtosis,
  REML = TRUE,
  control = ajuste_Kurtosis
)


# Model 4: Dialect × Following Vowel
# Excluding /u/

modelo_Kurtosis_4 <- lmer(
  Kurtosis ~ Dialect * Following_vowel +
    (1 | Participant) +
    (1 | Word),
  data = datos_Kurtosis_4,
  REML = TRUE,
  control = ajuste_Kurtosis
)


modelos_Kurtosis <- list(
  Model_1_Dialect = modelo_Kurtosis_1,
  Model_2_Dialect_Word_Type = modelo_Kurtosis_2,
  Model_3_Dialect_Lexical_Stress = modelo_Kurtosis_3,
  Model_4_Dialect_Following_Vowel = modelo_Kurtosis_4
)


# ============================================================
# 4. MODEL RESULTS EXTRACTION
# ============================================================

extraer_resultados_Kurtosis <- function(
    modelo,
    nombre) {
  
  # Fixed effects
  
  fixed <- as.data.frame(
    coef(summary(modelo))
  )
  
  fixed$Term <- rownames(fixed)
  rownames(fixed) <- NULL
  
  names(fixed) <- gsub(
    "Pr\\(>\\|t\\|\\)",
    "p",
    names(fixed)
  )
  
  fixed$Metric <- "Kurtosis"
  fixed$Model <- nombre
  fixed$Result_type <- "Fixed_effects"
  
  
  # Type III ANOVA
  
  anova_tabla <- as.data.frame(
    anova(modelo, type = 3)
  )
  
  anova_tabla$Term <- rownames(anova_tabla)
  rownames(anova_tabla) <- NULL
  
  anova_tabla$Metric <- "Kurtosis"
  anova_tabla$Model <- nombre
  anova_tabla$Result_type <- "Type_III_ANOVA"
  
  
  # Model information
  
  mf <- model.frame(modelo)
  
  info <- data.frame(
    Metric = "Kurtosis",
    Model = nombre,
    Result_type = "Model_information",
    N = nrow(mf),
    Participants = dplyr::n_distinct(mf$Participant),
    Words = dplyr::n_distinct(mf$Word),
    REML = TRUE,
    LogLik = as.numeric(logLik(modelo)),
    Residual_SD = sigma(modelo)
  )
  
  list(
    fixed = fixed,
    anova = anova_tabla,
    info = info
  )
}


resultados_Kurtosis <- lapply(
  seq_along(modelos_Kurtosis),
  function(i) {
    extraer_resultados_Kurtosis(
      modelos_Kurtosis[[i]],
      names(modelos_Kurtosis)[i]
    )
  }
)

names(resultados_Kurtosis) <- names(modelos_Kurtosis)


tabla_fixed_Kurtosis <- bind_rows(
  lapply(resultados_Kurtosis, `[[`, "fixed")
)

tabla_anova_Kurtosis <- bind_rows(
  lapply(resultados_Kurtosis, `[[`, "anova")
)

tabla_info_Kurtosis <- bind_rows(
  lapply(resultados_Kurtosis, `[[`, "info")
)


# ============================================================
# 5. RANDOM EFFECTS
# ============================================================

tabla_random_Kurtosis <- bind_rows(
  lapply(
    seq_along(modelos_Kurtosis),
    function(i) {
      
      random <- as.data.frame(
        VarCorr(modelos_Kurtosis[[i]])
      )
      
      random$Metric <- "Kurtosis"
      random$Model <- names(modelos_Kurtosis)[i]
      random$Result_type <- "Random_effects"
      
      random
    }
  )
)


# ============================================================
# 6. RESIDUAL DIAGNOSTICS
# ============================================================

diagnosticos_Kurtosis <- function(
    modelo,
    nombre) {
  
  residuos <- residuals(modelo)
  
  shapiro <- shapiro.test(residuos)
  
  lilliefors <- nortest::lillie.test(residuos)
  
  data.frame(
    Metric = "Kurtosis",
    Model = nombre,
    Result_type = "Residual_diagnostics",
    Shapiro_W = unname(shapiro$statistic),
    Shapiro_p = shapiro$p.value,
    Lilliefors_D = unname(lilliefors$statistic),
    Lilliefors_p = lilliefors$p.value
  )
}


tabla_diagnosticos_Kurtosis <- bind_rows(
  lapply(
    seq_along(modelos_Kurtosis),
    function(i) {
      diagnosticos_Kurtosis(
        modelos_Kurtosis[[i]],
        names(modelos_Kurtosis)[i]
      )
    }
  )
)


# ============================================================
# 7. DIAGNOSTIC FIGURES
# Four panels per model
# ============================================================

theme_Kurtosis <- theme_classic() +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    axis.title = element_text(
      face = "bold",
      size = 14
    ),
    axis.text = element_text(
      face = "bold",
      size = 12
    ),
    legend.title = element_text(
      face = "bold"
    ),
    legend.text = element_text(
      face = "bold"
    ),
    strip.text = element_text(
      face = "bold"
    ),
    legend.position = "right"
  )


crear_diagnosticos_Kurtosis <- function(modelo) {
  
  datos_diag <- data.frame(
    Fitted = fitted(modelo),
    Residuals = residuals(modelo)
  )
  
  
  # Residuals vs Fitted
  
  p1 <- ggplot(
    datos_diag,
    aes(
      x = Fitted,
      y = Residuals
    )
  ) +
    geom_point(
      color = "#4A83B8",
      alpha = 0.65
    ) +
    geom_hline(
      yintercept = 0,
      color = "#D66F65",
      linetype = "dashed",
      linewidth = 0.9
    ) +
    labs(
      title = "Residuals vs Fitted",
      x = "Fitted values",
      y = "Residuals"
    ) +
    theme_Kurtosis
  
  
  # Normal Q-Q
  
  p2 <- ggplot(
    datos_diag,
    aes(sample = Residuals)
  ) +
    stat_qq(
      color = "#4A83B8",
      alpha = 0.65
    ) +
    stat_qq_line(
      color = "#D66F65",
      linewidth = 0.9
    ) +
    labs(
      title = "Normal Q-Q",
      x = "Theoretical quantiles",
      y = "Sample quantiles"
    ) +
    theme_Kurtosis
  
  
  # Residual distribution
  
  p3 <- ggplot(
    datos_diag,
    aes(x = Residuals)
  ) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 30,
      fill = "#4A83B8",
      color = "white",
      alpha = 0.8
    ) +
    geom_density(
      color = "#D66F65",
      linewidth = 1
    ) +
    labs(
      title = "Residual distribution",
      x = "Residuals",
      y = "Density"
    ) +
    theme_Kurtosis
  
  
  # Scale-Location
  
  datos_diag$Sqrt_Abs_Residuals <- sqrt(
    abs(scale(datos_diag$Residuals))
  )
  
  p4 <- ggplot(
    datos_diag,
    aes(
      x = Fitted,
      y = Sqrt_Abs_Residuals
    )
  ) +
    geom_point(
      color = "#4A83B8",
      alpha = 0.65
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      color = "#D66F65",
      linewidth = 0.9
    ) +
    labs(
      title = "Scale-Location",
      x = "Fitted values",
      y = expression(sqrt("|Standardized residuals|"))
    ) +
    theme_Kurtosis
  
  
  (p1 | p2) / (p3 | p4)
}


figuras_diagnosticos_Kurtosis <- lapply(
  modelos_Kurtosis,
  crear_diagnosticos_Kurtosis
)

names(figuras_diagnosticos_Kurtosis) <- names(modelos_Kurtosis)


# ============================================================
# 8. POST HOC ANALYSES
# ============================================================


# Model 3: Lexical Stress

emm_Kurtosis_stress <- emmeans(
  modelo_Kurtosis_3,
  ~ Lexical_Stress
)

posthoc_Kurtosis_stress <- as.data.frame(
  pairs(
    emm_Kurtosis_stress,
    adjust = "holm"
  )
)

posthoc_Kurtosis_stress$Metric <- "Kurtosis"
posthoc_Kurtosis_stress$Model <- "Model_3"
posthoc_Kurtosis_stress$Result_type <- "Post_hoc_Lexical_Stress"


# Model 4: Dialect within each vowel

emm_Kurtosis_dialect <- emmeans(
  modelo_Kurtosis_4,
  ~ Dialect | Following_vowel
)

posthoc_Kurtosis_dialect <- as.data.frame(
  pairs(
    emm_Kurtosis_dialect,
    adjust = "holm"
  )
)

posthoc_Kurtosis_dialect$Metric <- "Kurtosis"
posthoc_Kurtosis_dialect$Model <- "Model_4"
posthoc_Kurtosis_dialect$Result_type <- "Post_hoc_Dialect_by_Vowel"


# Model 4: Vowel within each dialect

emm_Kurtosis_vowel <- emmeans(
  modelo_Kurtosis_4,
  ~ Following_vowel | Dialect
)

posthoc_Kurtosis_vowel <- as.data.frame(
  pairs(
    emm_Kurtosis_vowel,
    adjust = "holm"
  )
)

posthoc_Kurtosis_vowel$Metric <- "Kurtosis"
posthoc_Kurtosis_vowel$Model <- "Model_4"
posthoc_Kurtosis_vowel$Result_type <- "Post_hoc_Vowel_by_Dialect"


# EMMs for figures

emm_Kurtosis_stress_general <- as.data.frame(
  emmeans(
    modelo_Kurtosis_3,
    ~ Lexical_Stress
  )
)

emm_Kurtosis_stress_dialect <- as.data.frame(
  emmeans(
    modelo_Kurtosis_3,
    ~ Lexical_Stress * Dialect
  )
)

emm_Kurtosis_vowel_dialect <- as.data.frame(
  emmeans(
    modelo_Kurtosis_4,
    ~ Following_vowel * Dialect
  )
)


# ============================================================
# 9. EMM FIGURES
# ============================================================

theme_Kurtosis <- theme_classic() +
  theme(
    axis.title = element_text(size = 18),
    axis.text = element_text(size = 16),
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15),
    axis.line = element_line(linewidth = 1.1),
    axis.ticks = element_line(linewidth = 1),
    legend.position = "right"
  )


color_AND <- "#4A83B8"
color_STG <- "#D66F65"

formas_dialecto <- c(
  "AND" = 16,
  "STG" = 17
)

dodge_Kurtosis <- position_dodge(
  width = 0.18
)


# ------------------------------------------------------------
# Figure 1: Lexical Stress
# ------------------------------------------------------------

y_min_stress <- min(
  emm_Kurtosis_stress_general$lower.CL
)

y_max_stress <- max(
  emm_Kurtosis_stress_general$upper.CL
)

y_margin_stress <- (
  y_max_stress - y_min_stress
) * 0.15


fig_Kurtosis_stress_general <- ggplot(
  emm_Kurtosis_stress_general,
  aes(
    x = Lexical_Stress,
    y = emmean,
    group = 1
  )
) +
  geom_line(
    color = "black",
    linewidth = 1.8
  ) +
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.12,
    linewidth = 1.5,
    color = "black"
  ) +
  geom_point(
    color = "black",
    size = 4.5
  ) +
  coord_cartesian(
    ylim = c(
      y_min_stress - y_margin_stress,
      y_max_stress + y_margin_stress
    )
  ) +
  labs(
    x = "Lexical stress",
    y = "Kurtosis"
  ) +
  theme_Kurtosis


# ------------------------------------------------------------
# Figure 2: Lexical Stress × Dialect
# ------------------------------------------------------------

y_min_stress_dialect <- min(
  emm_Kurtosis_stress_dialect$lower.CL
)

y_max_stress_dialect <- max(
  emm_Kurtosis_stress_dialect$upper.CL
)

y_margin_stress_dialect <- (
  y_max_stress_dialect - y_min_stress_dialect
) * 0.15


fig_Kurtosis_stress_dialect <- ggplot(
  emm_Kurtosis_stress_dialect,
  aes(
    x = Lexical_Stress,
    y = emmean,
    color = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  geom_line(
    linewidth = 1.8,
    position = dodge_Kurtosis
  ) +
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.12,
    linewidth = 1.5,
    position = dodge_Kurtosis
  ) +
  geom_point(
    size = 4.5,
    position = dodge_Kurtosis
  ) +
  scale_color_manual(
    values = c(
      "AND" = color_AND,
      "STG" = color_STG
    )
  ) +
  scale_shape_manual(
    values = formas_dialecto
  ) +
  coord_cartesian(
    ylim = c(
      y_min_stress_dialect - y_margin_stress_dialect,
      y_max_stress_dialect + y_margin_stress_dialect
    )
  ) +
  labs(
    x = "Lexical stress",
    y = "Kurtosis",
    color = "Dialect",
    shape = "Dialect"
  ) +
  theme_Kurtosis


# ------------------------------------------------------------
# Figure 3: Following Vowel × Dialect
# ------------------------------------------------------------

y_min_vowel <- min(
  emm_Kurtosis_vowel_dialect$lower.CL
)

y_max_vowel <- max(
  emm_Kurtosis_vowel_dialect$upper.CL
)

y_margin_vowel <- (
  y_max_vowel - y_min_vowel
) * 0.15


fig_Kurtosis_vowel_dialect <- ggplot(
  emm_Kurtosis_vowel_dialect,
  aes(
    x = Following_vowel,
    y = emmean,
    color = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  geom_line(
    linewidth = 1.8,
    position = dodge_Kurtosis
  ) +
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.12,
    linewidth = 1.5,
    position = dodge_Kurtosis
  ) +
  geom_point(
    size = 4.5,
    position = dodge_Kurtosis
  ) +
  scale_color_manual(
    values = c(
      "AND" = color_AND,
      "STG" = color_STG
    )
  ) +
  scale_shape_manual(
    values = formas_dialecto
  ) +
  scale_x_discrete(
    labels = c(
      "a" = "/a/",
      "e" = "/e/",
      "i" = "/i/",
      "o" = "/o/"
    )
  ) +
  coord_cartesian(
    ylim = c(
      y_min_vowel - y_margin_vowel,
      y_max_vowel + y_margin_vowel
    )
  ) +
  labs(
    x = "Following vowel",
    y = "Kurtosis",
    color = "Dialect",
    shape = "Dialect"
  ) +
  theme_Kurtosis
# ------------------------------------------------------------
# 10.2. SAVE POST HOC FIGURES
# ------------------------------------------------------------

figuras_posthoc_Kurtosis <- list(
  
  Kurtosis_lexical_stress_general =
    fig_Kurtosis_stress_general,
  
  Kurtosis_lexical_stress_by_dialect =
    fig_Kurtosis_stress_dialect,
  
  Kurtosis_following_vowel_by_dialect =
    fig_Kurtosis_vowel_dialect
)


for (nombre in names(figuras_posthoc_Kurtosis)) {
  
  figura <- figuras_posthoc_Kurtosis[[nombre]]
  
  ggsave(
    filename = file.path(
      carpeta_posthoc_Kurtosis,
      paste0(nombre, ".png")
    ),
    plot = figura,
    width = 10,
    height = 7,
    dpi = 300,
    bg = "white"
  )
  
  ggsave(
    filename = file.path(
      carpeta_posthoc_Kurtosis,
      paste0(nombre, ".tiff")
    ),
    plot = figura,
    width = 10,
    height = 7,
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
}


# ------------------------------------------------------------
# 10.3. COMBINE AND SAVE RESULTS
# ------------------------------------------------------------

tabla_resultados_Kurtosis <- bind_rows(
  tabla_info_Kurtosis,
  tabla_anova_Kurtosis,
  tabla_fixed_Kurtosis,
  tabla_random_Kurtosis,
  tabla_diagnosticos_Kurtosis,
  posthoc_Kurtosis_stress,
  posthoc_Kurtosis_dialect,
  posthoc_Kurtosis_vowel
)

write.csv(
  tabla_resultados_Kurtosis,
  file.path(
    carpeta_Kurtosis,
    "Kurtosis_results.csv"
  ),
  row.names = FALSE,
  na = "",
  fileEncoding = "UTF-8"
)


# ------------------------------------------------------------
# 10.4. VERIFY FIGURE FILES
# ------------------------------------------------------------

archivos_diagnosticos_Kurtosis <- list.files(
  carpeta_diagnosticos_Kurtosis,
  full.names = TRUE
)

archivos_posthoc_Kurtosis <- list.files(
  carpeta_posthoc_Kurtosis,
  full.names = TRUE
)

cat("\nDIAGNOSTIC FIGURES SAVED:\n")
print(archivos_diagnosticos_Kurtosis)

cat("\nPOST HOC FIGURES SAVED:\n")
print(archivos_posthoc_Kurtosis)

if (
  length(archivos_diagnosticos_Kurtosis) != 8 ||
  length(archivos_posthoc_Kurtosis) != 6
) {
  warning(
    "The expected number of figure files was not generated. ",
    "Check the output folders and any errors above."
  )
}


# ============================================================
# 11. SAVE WORKSPACE
# ============================================================

save(
  datos_Kurtosis,
  datos_Kurtosis_4,
  modelos_Kurtosis,
  modelo_Kurtosis_1,
  modelo_Kurtosis_2,
  modelo_Kurtosis_3,
  modelo_Kurtosis_4,
  resultados_Kurtosis,
  tabla_info_Kurtosis,
  tabla_anova_Kurtosis,
  tabla_fixed_Kurtosis,
  tabla_random_Kurtosis,
  tabla_diagnosticos_Kurtosis,
  emm_Kurtosis_stress,
  posthoc_Kurtosis_stress,
  emm_Kurtosis_dialect,
  posthoc_Kurtosis_dialect,
  emm_Kurtosis_vowel,
  posthoc_Kurtosis_vowel,
  emm_Kurtosis_stress_general,
  emm_Kurtosis_stress_dialect,
  emm_Kurtosis_vowel_dialect,
  figuras_diagnosticos_Kurtosis,
  figuras_posthoc_Kurtosis,
  fig_Kurtosis_stress_general,
  fig_Kurtosis_stress_dialect,
  fig_Kurtosis_vowel_dialect,
  tabla_resultados_Kurtosis,
  file = file.path(
    carpeta_Kurtosis,
    "Kurtosis_workspace.RData"
  )
)


# ============================================================
# 12. COMPLETION MESSAGE
# ============================================================

cat(
  "\n============================================\n",
  "\nKURTOSIS ANALYSIS COMPLETED\n",
  "\nResults: ", carpeta_Kurtosis,
  "\nDiagnostics: ", carpeta_diagnosticos_Kurtosis,
  "\nPost hoc figures: ", carpeta_posthoc_Kurtosis,
  "\nCSV and workspace saved.",
  "\n============================================\n"
)





# ============================================================
# LINEAR MIXED-EFFECTS MODELS: DURATION
# Andalusian Spanish vs. Santiago de Chile Spanish
# ============================================================


# ============================================================
# 1. SETUP AND OUTPUT FOLDERS
# ============================================================

library(lme4)
library(lmerTest)
library(emmeans)
library(dplyr)
library(ggplot2)
library(nortest)
library(patchwork)

options(contrasts = c("contr.sum", "contr.poly"))

carpeta_Duration <- file.path(getwd(), "Duration")
carpeta_diagnosticos <- file.path(carpeta_Duration, "Diagnosticos")
carpeta_posthoc <- file.path(carpeta_Duration, "Post_hoc")

dir.create(carpeta_Duration, recursive = TRUE, showWarnings = FALSE)
dir.create(carpeta_diagnosticos, recursive = TRUE, showWarnings = FALSE)
dir.create(carpeta_posthoc, recursive = TRUE, showWarnings = FALSE)


# ============================================================
# 2. DATA PREPARATION
# ============================================================

if (!exists("datos")) {
  stop("The dataset 'datos' is not loaded.")
}

required_variables <- c(
  "Duration",
  "Dialect",
  "Participant",
  "Word",
  "Word_Type",
  "Lexical_Stress",
  "Following_vowel",
  "FollowingVowel_Included"
)

missing_variables <- setdiff(required_variables, names(datos))

if (length(missing_variables) > 0) {
  stop(
    paste(
      "Missing variables:",
      paste(missing_variables, collapse = ", ")
    )
  )
}

datos_Duration <- datos %>%
  filter(!is.na(Duration)) %>%
  droplevels()

datos_Duration_4 <- datos_Duration %>%
  filter(
    FollowingVowel_Included == 1,
    !is.na(Following_vowel)
  ) %>%
  droplevels()


# ============================================================
# 3. LMM FITTING
# ============================================================

control_Duration <- lmerControl(
  optimizer = "bobyqa"
)


# MODEL 1: DIALECT

modelo_Duration_1 <- lmer(
  Duration ~ Dialect +
    (1 | Participant) +
    (1 | Word),
  data = datos_Duration,
  REML = TRUE,
  control = control_Duration
)


# MODEL 2: DIALECT × WORD TYPE

modelo_Duration_2 <- lmer(
  Duration ~ Dialect * Word_Type +
    (1 | Participant) +
    (1 | Word),
  data = datos_Duration,
  REML = TRUE,
  control = control_Duration
)


# MODEL 3: DIALECT × LEXICAL STRESS

modelo_Duration_3 <- lmer(
  Duration ~ Dialect * Lexical_Stress +
    (1 | Participant) +
    (1 | Word),
  data = datos_Duration,
  REML = TRUE,
  control = control_Duration
)


# MODEL 4: DIALECT × FOLLOWING VOWEL
# Excluding /u/

modelo_Duration_4 <- lmer(
  Duration ~ Dialect * Following_vowel +
    (1 | Participant) +
    (1 | Word),
  data = datos_Duration_4,
  REML = TRUE,
  control = control_Duration
)


# ============================================================
# 4. MODEL RESULTS EXTRACTION
# ============================================================

extraer_modelo_Duration <- function(
    modelo,
    nombre_modelo,
    datos_modelo
) {
  
  # Fixed effects
  
  fixed <- as.data.frame(
    coef(summary(modelo))
  )
  
  fixed$Term <- rownames(fixed)
  rownames(fixed) <- NULL
  
  names(fixed)[names(fixed) == "Pr(>|t|)"] <- "p"
  
  fixed$Metric <- "Duration"
  fixed$Model <- nombre_modelo
  fixed$Result_type <- "Fixed_effects"
  
  
  # Type III ANOVA
  
  anova_table <- as.data.frame(
    anova(modelo, type = 3)
  )
  
  anova_table$Source <- rownames(anova_table)
  rownames(anova_table) <- NULL
  
  anova_table$Metric <- "Duration"
  anova_table$Model <- nombre_modelo
  anova_table$Result_type <- "Type_III_ANOVA"
  
  
  # Model information
  
  model_info <- data.frame(
    REML = TRUE,
    LogLik = as.numeric(logLik(modelo)),
    AIC = AIC(modelo),
    BIC = BIC(modelo),
    Residual_SD = sigma(modelo),
    Metric = "Duration",
    Model = nombre_modelo,
    Result_type = "Model_information"
  )
  
  
  # Sample information
  
  sample_info <- data.frame(
    N = nobs(modelo),
    Participants = n_distinct(
      model.frame(modelo)$Participant
    ),
    Words = n_distinct(
      model.frame(modelo)$Word
    ),
    Metric = "Duration",
    Model = nombre_modelo,
    Result_type = "Sample_information"
  )
  
  
  list(
    fixed = fixed,
    anova = anova_table,
    model_info = model_info,
    sample = sample_info
  )
}


resultados_modelo_1 <- extraer_modelo_Duration(
  modelo_Duration_1,
  "Model_1",
  datos_Duration
)

resultados_modelo_2 <- extraer_modelo_Duration(
  modelo_Duration_2,
  "Model_2",
  datos_Duration
)

resultados_modelo_3 <- extraer_modelo_Duration(
  modelo_Duration_3,
  "Model_3",
  datos_Duration
)

resultados_modelo_4 <- extraer_modelo_Duration(
  modelo_Duration_4,
  "Model_4",
  datos_Duration_4
)


# ============================================================
# 5. RANDOM EFFECTS
# ============================================================

extraer_random_Duration <- function(modelo, nombre_modelo) {
  
  random <- as.data.frame(
    VarCorr(modelo)
  )
  
  random$Metric <- "Duration"
  random$Model <- nombre_modelo
  random$Result_type <- "Random_effects"
  
  random
}


random_Duration_1 <- extraer_random_Duration(
  modelo_Duration_1, "Model_1"
)

random_Duration_2 <- extraer_random_Duration(
  modelo_Duration_2, "Model_2"
)

random_Duration_3 <- extraer_random_Duration(
  modelo_Duration_3, "Model_3"
)

random_Duration_4 <- extraer_random_Duration(
  modelo_Duration_4, "Model_4"
)

random_Duration <- bind_rows(
  random_Duration_1,
  random_Duration_2,
  random_Duration_3,
  random_Duration_4
)


# ============================================================
# 6. RESIDUAL DIAGNOSTICS
# ============================================================

diagnosticos_residuos_Duration <- function(
    modelo,
    nombre_modelo
) {
  
  residuos <- residuals(modelo)
  
  shapiro_result <- shapiro.test(residuos)
  lilliefors_result <- nortest::lillie.test(residuos)
  
  data.frame(
    Shapiro_W = unname(shapiro_result$statistic),
    Shapiro_p = shapiro_result$p.value,
    Lilliefors_D = unname(lilliefors_result$statistic),
    Lilliefors_p = lilliefors_result$p.value,
    Metric = "Duration",
    Model = nombre_modelo,
    Result_type = "Residual_normality"
  )
}


normality_Duration_1 <- diagnosticos_residuos_Duration(
  modelo_Duration_1, "Model_1"
)

normality_Duration_2 <- diagnosticos_residuos_Duration(
  modelo_Duration_2, "Model_2"
)

normality_Duration_3 <- diagnosticos_residuos_Duration(
  modelo_Duration_3, "Model_3"
)

normality_Duration_4 <- diagnosticos_residuos_Duration(
  modelo_Duration_4, "Model_4"
)

normality_Duration <- bind_rows(
  normality_Duration_1,
  normality_Duration_2,
  normality_Duration_3,
  normality_Duration_4
)


# ============================================================
# 7. DIAGNOSTIC FIGURES
# Four panels per model
# Residuals pooled across dialects
# ============================================================

crear_diagnosticos_Duration <- function(
    modelo,
    numero_modelo
) {
  
  residuos <- residuals(modelo)
  ajustados <- fitted(modelo)
  
  residuos_estandarizados <- as.numeric(
    scale(residuos)
  )
  
  diagnostic_data <- data.frame(
    fitted = ajustados,
    residuals = residuos,
    standardized = residuos_estandarizados
  )
  
  color_AND <- "#4A83B8"
  color_STG <- "#D66F65"
  
  
  # A. Normal Q-Q plot
  
  p1 <- ggplot(
    diagnostic_data,
    aes(sample = standardized)
  ) +
    stat_qq(
      color = color_AND,
      alpha = 0.65
    ) +
    stat_qq_line(
      color = color_STG,
      linewidth = 1
    ) +
    labs(
      title = "A. Normal Q-Q plot",
      x = "Theoretical quantiles",
      y = "Standardized residuals"
    ) +
    theme_classic()
  
  
  # B. Residuals vs fitted
  
  p2 <- ggplot(
    diagnostic_data,
    aes(x = fitted, y = residuals)
  ) +
    geom_point(
      color = color_AND,
      alpha = 0.5
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = color_STG,
      linewidth = 1
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      color = color_STG,
      linewidth = 1
    ) +
    labs(
      title = "B. Residuals vs fitted",
      x = "Fitted values",
      y = "Residuals"
    ) +
    theme_classic()
  
  
  # C. Histogram of residuals
  
  p3 <- ggplot(
    diagnostic_data,
    aes(x = residuals)
  ) +
    geom_histogram(
      bins = 30,
      fill = color_AND,
      color = "white",
      alpha = 0.8
    ) +
    geom_density(
      aes(y = after_stat(count)),
      color = color_STG,
      linewidth = 1
    ) +
    labs(
      title = "C. Histogram of residuals",
      x = "Residuals",
      y = "Frequency"
    ) +
    theme_classic()
  
  
  # D. Scale-location
  
  p4 <- ggplot(
    diagnostic_data,
    aes(
      x = fitted,
      y = sqrt(abs(standardized))
    )
  ) +
    geom_point(
      color = color_AND,
      alpha = 0.5
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      color = color_STG,
      linewidth = 1
    ) +
    labs(
      title = "D. Scale-location",
      x = "Fitted values",
      y = expression(sqrt("|Standardized residuals|"))
    ) +
    theme_classic()
  
  
  diagnostic_figure <- (
    (p1 | p2) /
      (p3 | p4)
  ) +
    plot_annotation(
      title = paste(
        "Duration - Model",
        numero_modelo,
        "Diagnostics"
      )
    )
  
  
  # Save PNG
  
  ggsave(
    file.path(
      carpeta_diagnosticos,
      paste0("Model_", numero_modelo, "_Diagnostics.png")
    ),
    plot = diagnostic_figure,
    width = 10,
    height = 8,
    dpi = 300
  )
  
  
  # Save TIFF
  
  ggsave(
    file.path(
      carpeta_diagnosticos,
      paste0("Model_", numero_modelo, "_Diagnostics.tiff")
    ),
    plot = diagnostic_figure,
    width = 10,
    height = 8,
    dpi = 600,
    compression = "lzw"
  )
  
  diagnostic_figure
}


diagnosticos_modelo_1 <- crear_diagnosticos_Duration(
  modelo_Duration_1, 1
)

diagnosticos_modelo_2 <- crear_diagnosticos_Duration(
  modelo_Duration_2, 2
)

diagnosticos_modelo_3 <- crear_diagnosticos_Duration(
  modelo_Duration_3, 3
)

diagnosticos_modelo_4 <- crear_diagnosticos_Duration(
  modelo_Duration_4, 4
)


# ============================================================
# 8. POST HOC ANALYSES - MODEL 3
# DIALECT × LEXICAL STRESS
# ============================================================

# 8.1 Dialect comparisons within each stress condition

emm_Duration_Dialect_Stress <- emmeans(
  modelo_Duration_3,
  specs = "Dialect",
  by = "Lexical_Stress"
)

posthoc_Duration_Dialect_Stress <- pairs(
  emm_Duration_Dialect_Stress,
  adjust = "holm"
)


# 8.2 Stress comparisons within each dialect

emm_Duration_Stress_Dialect <- emmeans(
  modelo_Duration_3,
  specs = "Lexical_Stress",
  by = "Dialect"
)

posthoc_Duration_Stress_Dialect <- pairs(
  emm_Duration_Stress_Dialect,
  adjust = "holm"
)


# 8.3 Overall stress comparison, averaged across dialects

emm_Duration_Stress <- emmeans(
  modelo_Duration_3,
  ~ Lexical_Stress
)

posthoc_Duration_Stress <- pairs(
  emm_Duration_Stress,
  adjust = "holm"
)


# ============================================================
# 9. POST HOC ANALYSES - MODEL 4
# DIALECT × FOLLOWING VOWEL
# ============================================================

# 9.1 Dialect comparisons within each vowel

emm_Duration_Dialect_Vowel <- emmeans(
  modelo_Duration_4,
  specs = "Dialect",
  by = "Following_vowel"
)

posthoc_Duration_Dialect_Vowel <- pairs(
  emm_Duration_Dialect_Vowel,
  adjust = "holm"
)


# 9.2 Vowel comparisons within each dialect

emm_Duration_Vowel_Dialect <- emmeans(
  modelo_Duration_4,
  specs = "Following_vowel",
  by = "Dialect"
)

posthoc_Duration_Vowel_Dialect <- pairs(
  emm_Duration_Vowel_Dialect,
  adjust = "holm"
)


# ============================================================
# 10. EMM FIGURES
# ============================================================

color_AND <- "#4A83B8"
color_STG <- "#D66F65"

formas_dialecto <- c(
  "AND" = 16,
  "STG" = 17
)


# ------------------------------------------------------------
# FIGURE 1: DURATION BY LEXICAL STRESS
# Overall - averaged across dialects
# ------------------------------------------------------------

df_Duration_Stress <- as.data.frame(
  emm_Duration_Stress
) %>%
  mutate(
    Lexical_Stress = factor(
      Lexical_Stress,
      levels = c("stressed", "unstressed")
    )
  )


y_min_stress <- min(df_Duration_Stress$lower.CL)
y_max_stress <- max(df_Duration_Stress$upper.CL)

y_padding_stress <- (
  y_max_stress - y_min_stress
) * 0.15


figure_Duration_Stress <- ggplot(
  df_Duration_Stress,
  aes(
    x = Lexical_Stress,
    y = emmean,
    group = 1
  )
) +
  
  geom_line(
    color = "black",
    linewidth = 1.6
  ) +
  
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    color = "black",
    width = 0.08,
    linewidth = 1.2
  ) +
  
  geom_point(
    color = "black",
    size = 4.5
  ) +
  
  coord_cartesian(
    ylim = c(
      y_min_stress - y_padding_stress,
      y_max_stress + y_padding_stress
    )
  ) +
  
  labs(
    x = "Lexical stress",
    y = "Duration (ms)"
  ) +
  
  theme_classic() +
  
  theme(
    axis.title = element_text(
      size = 15,
      face = "plain"
    ),
    axis.text = element_text(
      size = 13,
      color = "black"
    ),
    axis.line = element_line(linewidth = 1.1),
    axis.ticks = element_line(linewidth = 1)
  )


print(figure_Duration_Stress)


# Save PNG

ggsave(
  file.path(
    carpeta_posthoc,
    "Duration_Lexical_Stress.png"
  ),
  plot = figure_Duration_Stress,
  width = 10,
  height = 5.5,
  dpi = 300
)


# Save TIFF

ggsave(
  file.path(
    carpeta_posthoc,
    "Duration_Lexical_Stress.tiff"
  ),
  plot = figure_Duration_Stress,
  width = 10,
  height = 5.5,
  dpi = 600,
  compression = "lzw"
)


# ------------------------------------------------------------
# FIGURE 2: DURATION BY LEXICAL STRESS × DIALECT
# Estimated marginal means with 95% CI
# ------------------------------------------------------------

df_Duration_Stress_Dialect <- as.data.frame(
  emm_Duration_Stress_Dialect
) %>%
  mutate(
    Lexical_Stress = factor(
      Lexical_Stress,
      levels = c("unstressed", "stressed")
    ),
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    )
  )


dodge_Duration <- position_dodge(width = 0.75)


figure_Duration_Stress_Dialect <- ggplot(
  df_Duration_Stress_Dialect,
  aes(
    x = Lexical_Stress,
    y = emmean,
    fill = Dialect
  )
) +
  
  geom_col(
    position = dodge_Duration,
    width = 0.65,
    colour = "black",
    linewidth = 0.3
  ) +
  
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    position = dodge_Duration,
    width = 0.18,
    linewidth = 0.6
  ) +
  
  scale_fill_manual(
    values = c(
      "AND" = color_AND,
      "STG" = color_STG
    ),
    breaks = c("AND", "STG"),
    labels = c(
      "AND" = "AND",
      "STG" = "STG"
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      "unstressed" = "Unstressed",
      "stressed" = "Stressed"
    )
  ) +
  
  labs(
    x = "Lexical stress",
    y = "Duration (ms)",
    fill = NULL
  ) +
  
  theme_classic() +
  
  theme(
    axis.title = element_text(
      size = 15,
      face = "plain"
    ),
    axis.text = element_text(
      size = 13,
      color = "black"
    ),
    axis.line = element_line(linewidth = 1.1),
    axis.ticks = element_line(linewidth = 1),
    legend.text = element_text(size = 12),
    legend.position = "right"
  )


print(figure_Duration_Stress_Dialect)


# Save PNG

ggsave(
  file.path(
    carpeta_posthoc,
    "Duration_Lexical_Stress_by_Dialect.png"
  ),
  plot = figure_Duration_Stress_Dialect,
  width = 10,
  height = 5.5,
  dpi = 300
)


# Save TIFF

ggsave(
  file.path(
    carpeta_posthoc,
    "Duration_Lexical_Stress_by_Dialect.tiff"
  ),
  plot = figure_Duration_Stress_Dialect,
  width = 10,
  height = 5.5,
  dpi = 600,
  compression = "lzw"
)


# ============================================================
# 11. SAVE RESULTS
# ============================================================

extraer_posthoc_Duration <- function(
    posthoc,
    nombre_modelo,
    nombre_resultado
) {
  
  resultado <- as.data.frame(posthoc)
  
  resultado$Metric <- "Duration"
  resultado$Model <- nombre_modelo
  resultado$Result_type <- nombre_resultado
  
  resultado
}


resultados_posthoc_1 <- extraer_posthoc_Duration(
  posthoc_Duration_Dialect_Stress,
  "Model_3",
  "Post_hoc_Dialect_within_Lexical_Stress"
)

resultados_posthoc_2 <- extraer_posthoc_Duration(
  posthoc_Duration_Stress_Dialect,
  "Model_3",
  "Post_hoc_Lexical_Stress_within_Dialect"
)

resultados_posthoc_3 <- extraer_posthoc_Duration(
  posthoc_Duration_Stress,
  "Model_3",
  "Post_hoc_Lexical_Stress_overall"
)

resultados_posthoc_4 <- extraer_posthoc_Duration(
  posthoc_Duration_Dialect_Vowel,
  "Model_4",
  "Post_hoc_Dialect_within_Following_Vowel"
)

resultados_posthoc_5 <- extraer_posthoc_Duration(
  posthoc_Duration_Vowel_Dialect,
  "Model_4",
  "Post_hoc_Following_Vowel_within_Dialect"
)


todos_resultados_Duration <- list(
  
  # Model 1
  
  resultados_modelo_1$fixed,
  resultados_modelo_1$anova,
  resultados_modelo_1$model_info,
  resultados_modelo_1$sample,
  random_Duration_1,
  normality_Duration_1,
  
  # Model 2
  
  resultados_modelo_2$fixed,
  resultados_modelo_2$anova,
  resultados_modelo_2$model_info,
  resultados_modelo_2$sample,
  random_Duration_2,
  normality_Duration_2,
  
  # Model 3
  
  resultados_modelo_3$fixed,
  resultados_modelo_3$anova,
  resultados_modelo_3$model_info,
  resultados_modelo_3$sample,
  random_Duration_3,
  normality_Duration_3,
  
  # Model 4
  
  resultados_modelo_4$fixed,
  resultados_modelo_4$anova,
  resultados_modelo_4$model_info,
  resultados_modelo_4$sample,
  random_Duration_4,
  normality_Duration_4,
  
  # Post hoc
  
  resultados_posthoc_1,
  resultados_posthoc_2,
  resultados_posthoc_3,
  resultados_posthoc_4,
  resultados_posthoc_5
)


Duration_results <- bind_rows(
  todos_resultados_Duration
)


write.csv(
  Duration_results,
  file.path(
    carpeta_Duration,
    "Duration_results.csv"
  ),
  row.names = FALSE,
  na = ""
)


# ============================================================
# 12. SAVE WORKSPACE
# ============================================================

save(
  datos_Duration,
  datos_Duration_4,
  
  modelo_Duration_1,
  modelo_Duration_2,
  modelo_Duration_3,
  modelo_Duration_4,
  
  resultados_modelo_1,
  resultados_modelo_2,
  resultados_modelo_3,
  resultados_modelo_4,
  
  random_Duration,
  normality_Duration,
  
  emm_Duration_Dialect_Stress,
  emm_Duration_Stress_Dialect,
  emm_Duration_Stress,
  emm_Duration_Dialect_Vowel,
  emm_Duration_Vowel_Dialect,
  
  posthoc_Duration_Dialect_Stress,
  posthoc_Duration_Stress_Dialect,
  posthoc_Duration_Stress,
  posthoc_Duration_Dialect_Vowel,
  posthoc_Duration_Vowel_Dialect,
  
  Duration_results,
  
  df_Duration_Stress,
  df_Duration_Stress_Dialect,
  
  figure_Duration_Stress,
  figure_Duration_Stress_Dialect,
  
  diagnosticos_modelo_1,
  diagnosticos_modelo_2,
  diagnosticos_modelo_3,
  diagnosticos_modelo_4,
  
  file = file.path(
    carpeta_Duration,
    "Duration_workspace.RData"
  )
)


# ============================================================
# COMPLETION MESSAGE
# ============================================================

cat(
  "\nDURATION ANALYSIS COMPLETED\n",
  "\nResults folder: ", carpeta_Duration,
  "\nCSV: Duration_results.csv",
  "\nWorkspace: Duration_workspace.RData",
  "\nDiagnostics: Diagnosticos/",
  "\nFigures: Post_hoc/",
  "\n",
  sep = ""
)



# ============================================================
# LINEAR MIXED-EFFECTS MODELS: VFdiff
# Andalusian Spanish vs. Santiago Chilean Spanish
# ============================================================


# ============================================================
# 1. SETUP AND OUTPUT FOLDERS
# ============================================================

library(lme4)
library(lmerTest)
library(emmeans)
library(dplyr)
library(tidyr)
library(ggplot2)
library(nortest)
library(performance)
library(patchwork)
library(tibble)

options(contrasts = c("contr.sum", "contr.poly"))

output_dir <- file.path(getwd(), "VFdiff")

diagnostics_dir <- file.path(
  output_dir,
  "Diagnosticos"
)

posthoc_dir <- file.path(
  output_dir,
  "Post_hoc"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  diagnostics_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  posthoc_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. DATA PREPARATION
# ============================================================

if (!exists("datos")) {
  stop("The dataset 'datos' is not loaded.")
}

required_variables <- c(
  "VFdiff",
  "Dialect",
  "Participant",
  "Word",
  "Word_Type",
  "Lexical_Stress",
  "Following_vowel",
  "FollowingVowel_Included"
)

missing_variables <- setdiff(
  required_variables,
  names(datos)
)

if (length(missing_variables) > 0) {
  stop(
    paste(
      "Missing variables:",
      paste(missing_variables, collapse = ", ")
    )
  )
}

datos_VFdiff <- datos %>%
  filter(
    !is.na(VFdiff),
    !is.na(Dialect),
    !is.na(Participant),
    !is.na(Word),
    !is.na(Word_Type),
    !is.na(Lexical_Stress)
  ) %>%
  mutate(
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    ),
    Word_Type = factor(Word_Type),
    Lexical_Stress = factor(Lexical_Stress)
  ) %>%
  droplevels()


# Model 4: exclude /u/

datos_VFdiff_4 <- datos_VFdiff %>%
  filter(
    FollowingVowel_Included == 1,
    !is.na(Following_vowel)
  ) %>%
  mutate(
    Following_vowel = factor(Following_vowel)
  ) %>%
  droplevels()


# ============================================================
# 3. LMM FITTING
# ============================================================

control_VFdiff <- lmerControl(
  optimizer = "bobyqa"
)


# MODEL 1: DIALECT

modelo_VFdiff_1 <- lmer(
  VFdiff ~ Dialect +
    (1 | Participant) +
    (1 | Word),
  data = datos_VFdiff,
  REML = TRUE,
  control = control_VFdiff
)


# MODEL 2: DIALECT × WORD TYPE

modelo_VFdiff_2 <- lmer(
  VFdiff ~ Dialect * Word_Type +
    (1 | Participant) +
    (1 | Word),
  data = datos_VFdiff,
  REML = TRUE,
  control = control_VFdiff
)


# MODEL 3: DIALECT × LEXICAL STRESS

modelo_VFdiff_3 <- lmer(
  VFdiff ~ Dialect * Lexical_Stress +
    (1 | Participant) +
    (1 | Word),
  data = datos_VFdiff,
  REML = TRUE,
  control = control_VFdiff
)


# MODEL 4: DIALECT × FOLLOWING VOWEL
# Excluding /u/

modelo_VFdiff_4 <- lmer(
  VFdiff ~ Dialect * Following_vowel +
    (1 | Participant) +
    (1 | Word),
  data = datos_VFdiff_4,
  REML = TRUE,
  control = control_VFdiff
)


# ============================================================
# 4. MODEL RESULTS EXTRACTION
# ============================================================

extraer_resultados_VFdiff <- function(
    modelo,
    nombre_modelo
) {
  
  # Fixed effects
  
  fixed <- as.data.frame(
    coef(summary(modelo))
  ) %>%
    rownames_to_column("Term")
  
  names(fixed)[
    names(fixed) == "Pr(>|t|)"
  ] <- "p"
  
  fixed <- fixed %>%
    mutate(
      Metric = "VFdiff",
      Model = nombre_modelo,
      Result_type = "Fixed_effects"
    )
  
  
  # Type III ANOVA
  
  anova_results <- as.data.frame(
    anova(
      modelo,
      type = 3,
      ddf = "Satterthwaite"
    )
  ) %>%
    rownames_to_column("Term") %>%
    mutate(
      Metric = "VFdiff",
      Model = nombre_modelo,
      Result_type = "Type_III_ANOVA"
    )
  
  
  # Random effects
  
  random <- as.data.frame(
    VarCorr(modelo)
  ) %>%
    mutate(
      Metric = "VFdiff",
      Model = nombre_modelo,
      Result_type = "Random_effects"
    )
  
  
  # R-squared
  
  r2 <- performance::r2_nakagawa(modelo)
  
  model_fit <- data.frame(
    Metric = "VFdiff",
    Model = nombre_modelo,
    Result_type = "Model_fit",
    R2m = r2$R2_marginal,
    R2c = r2$R2_conditional
  )
  
  
  # Residual normality
  
  residuos <- residuals(modelo)
  
  shapiro <- shapiro.test(residuos)
  lilliefors <- nortest::lillie.test(residuos)
  
  normality <- data.frame(
    Metric = "VFdiff",
    Model = nombre_modelo,
    Result_type = "Residual_normality",
    Shapiro_W = unname(shapiro$statistic),
    Shapiro_p = shapiro$p.value,
    Lilliefors_D = unname(lilliefors$statistic),
    Lilliefors_p = lilliefors$p.value
  )
  
  
  # Sample information from model frame
  
  model_data <- model.frame(modelo)
  
  sample_info <- data.frame(
    Metric = "VFdiff",
    Model = nombre_modelo,
    Result_type = "Sample_information",
    N = nrow(model_data),
    Participants = n_distinct(model_data$Participant),
    Words = n_distinct(model_data$Word)
  )
  
  
  bind_rows(
    fixed,
    anova_results,
    random,
    model_fit,
    normality,
    sample_info
  )
}


# ============================================================
# 5. EXTRACT RESULTS FROM ALL FOUR MODELS
# ============================================================

results_model_1 <- extraer_resultados_VFdiff(
  modelo_VFdiff_1,
  "Model_1"
)

results_model_2 <- extraer_resultados_VFdiff(
  modelo_VFdiff_2,
  "Model_2"
)

results_model_3 <- extraer_resultados_VFdiff(
  modelo_VFdiff_3,
  "Model_3"
)

results_model_4 <- extraer_resultados_VFdiff(
  modelo_VFdiff_4,
  "Model_4"
)

VFdiff_results <- bind_rows(
  results_model_1,
  results_model_2,
  results_model_3,
  results_model_4
)


# ============================================================
# 6. POST HOC ANALYSES: MODEL 3
# DIALECT × LEXICAL STRESS
# ============================================================

emm_VFdiff_3 <- emmeans(
  modelo_VFdiff_3,
  ~ Dialect * Lexical_Stress
)


# 6.1 DIALECT WITHIN EACH LEXICAL STRESS CONDITION

emm_dialect_stress <- emmeans(
  modelo_VFdiff_3,
  ~ Dialect | Lexical_Stress
)

posthoc_dialect_stress_raw <- pairs(
  emm_dialect_stress,
  adjust = "none"
)

results_dialect_stress_raw <- as.data.frame(
  summary(
    posthoc_dialect_stress_raw,
    infer = TRUE
  )
)


# Global Holm adjustment

posthoc_dialect_stress_holm <- update(
  posthoc_dialect_stress_raw,
  by = NULL,
  adjust = "holm"
)

results_dialect_stress_holm <- as.data.frame(
  summary(
    posthoc_dialect_stress_holm,
    infer = TRUE
  )
)


# Combine raw and adjusted p-values

results_dialect_stress <- results_dialect_stress_raw %>%
  select(
    Lexical_Stress,
    contrast,
    estimate,
    SE,
    df,
    t.ratio,
    p.value
  ) %>%
  rename(
    p_raw = p.value
  ) %>%
  left_join(
    results_dialect_stress_holm %>%
      select(
        Lexical_Stress,
        contrast,
        p.value
      ) %>%
      rename(
        pHolm = p.value
      ),
    by = c("Lexical_Stress", "contrast")
  )


# 6.2 LEXICAL STRESS WITHIN EACH DIALECT

emm_stress_dialect <- emmeans(
  modelo_VFdiff_3,
  ~ Lexical_Stress | Dialect
)

posthoc_stress_dialect <- pairs(
  emm_stress_dialect,
  adjust = "holm"
)

results_stress_dialect <- as.data.frame(
  summary(
    posthoc_stress_dialect,
    infer = TRUE
  )
)


# Add identifiers

results_dialect_stress <- results_dialect_stress %>%
  mutate(
    Metric = "VFdiff",
    Model = "Model_3",
    Result_type = "Post_hoc_Dialect_within_Lexical_Stress"
  )

results_stress_dialect <- results_stress_dialect %>%
  mutate(
    Metric = "VFdiff",
    Model = "Model_3",
    Result_type = "Post_hoc_Lexical_Stress_within_Dialect"
  )


# ============================================================
# 7. POST HOC ANALYSES: MODEL 4
# DIALECT × FOLLOWING VOWEL
# ============================================================

emm_VFdiff_4 <- emmeans(
  modelo_VFdiff_4,
  ~ Dialect * Following_vowel
)


# 7.1 DIALECT WITHIN EACH FOLLOWING VOWEL

emm_dialect_vowel <- emmeans(
  modelo_VFdiff_4,
  ~ Dialect | Following_vowel
)

posthoc_dialect_vowel_raw <- pairs(
  emm_dialect_vowel,
  reverse = TRUE,
  adjust = "none"
)

results_dialect_vowel_raw <- as.data.frame(
  summary(
    posthoc_dialect_vowel_raw,
    infer = TRUE
  )
)


# Global Holm adjustment across vowel-conditioned contrasts

posthoc_dialect_vowel_holm <- update(
  posthoc_dialect_vowel_raw,
  by = NULL,
  adjust = "holm"
)

results_dialect_vowel_holm <- as.data.frame(
  summary(
    posthoc_dialect_vowel_holm,
    infer = TRUE
  )
)


# Combine raw and adjusted p-values

results_dialect_vowel <- results_dialect_vowel_raw %>%
  select(
    Following_vowel,
    contrast,
    estimate,
    SE,
    df,
    t.ratio,
    p.value
  ) %>%
  rename(
    p_raw = p.value
  ) %>%
  left_join(
    results_dialect_vowel_holm %>%
      select(
        Following_vowel,
        contrast,
        p.value
      ) %>%
      rename(
        pHolm = p.value
      ),
    by = c("Following_vowel", "contrast")
  )


# 7.2 FOLLOWING VOWEL WITHIN EACH DIALECT

emm_vowel_dialect <- emmeans(
  modelo_VFdiff_4,
  ~ Following_vowel | Dialect
)

posthoc_vowel_dialect <- pairs(
  emm_vowel_dialect,
  adjust = "holm"
)

results_vowel_dialect <- as.data.frame(
  summary(
    posthoc_vowel_dialect,
    infer = TRUE
  )
)


# Add identifiers

results_dialect_vowel <- results_dialect_vowel %>%
  mutate(
    Metric = "VFdiff",
    Model = "Model_4",
    Result_type = "Post_hoc_Dialect_within_Following_Vowel"
  )

results_vowel_dialect <- results_vowel_dialect %>%
  mutate(
    Metric = "VFdiff",
    Model = "Model_4",
    Result_type = "Post_hoc_Following_Vowel_within_Dialect"
  )


# ============================================================
# 8. COMBINE ALL RESULTS
# ============================================================

VFdiff_results <- bind_rows(
  VFdiff_results,
  results_dialect_stress,
  results_stress_dialect,
  results_dialect_vowel,
  results_vowel_dialect
)


# ============================================================
# 9. SAVE FIGURE FUNCTION
# PNG 300 dpi AND TIFF 600 dpi
# ============================================================

save_figure_VFdiff <- function(
    plot,
    filename,
    folder,
    width,
    height
) {
  
  ggsave(
    filename = file.path(
      folder,
      paste0(filename, ".png")
    ),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )
  
  ggsave(
    filename = file.path(
      folder,
      paste0(filename, ".tiff")
    ),
    plot = plot,
    device = "tiff",
    width = width,
    height = height,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
}


# ============================================================
# 10. RESIDUAL DIAGNOSTIC FIGURES
# FOUR PANELS PER MODEL
# POOLED RESIDUALS ACROSS DIALECTS
# ============================================================

crear_diagnosticos_VFdiff <- function(
    modelo,
    nombre_modelo
) {
  
  diagnostic_data <- data.frame(
    fitted = fitted(modelo),
    residuals = residuals(modelo)
  )
  
  diagnostic_data$standardized_residuals <-
    as.numeric(scale(diagnostic_data$residuals))
  
  
  # A. Normal Q-Q plot
  
  p1 <- ggplot(
    diagnostic_data,
    aes(sample = standardized_residuals)
  ) +
    stat_qq(
      color = "#4A83B8",
      alpha = 0.65
    ) +
    stat_qq_line(
      color = "#D66F65",
      linewidth = 1
    ) +
    labs(
      title = "Normal Q-Q plot",
      x = "Theoretical quantiles",
      y = "Standardized residuals"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold")
    )
  
  
  # B. Residual distribution
  
  p2 <- ggplot(
    diagnostic_data,
    aes(x = residuals)
  ) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 30,
      fill = "#8CB4D8",
      color = "white",
      alpha = 0.85
    ) +
    geom_density(
      color = "#D66F65",
      linewidth = 1.1
    ) +
    labs(
      title = "Residual distribution",
      x = "Residuals",
      y = "Density"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold")
    )
  
  
  # C. Residuals vs fitted
  
  p3 <- ggplot(
    diagnostic_data,
    aes(
      x = fitted,
      y = standardized_residuals
    )
  ) +
    geom_point(
      color = "#4A83B8",
      alpha = 0.55,
      size = 1.8
    ) +
    geom_smooth(
      method = "loess",
      se = TRUE,
      color = "#D66F65",
      fill = "#D66F65",
      alpha = 0.15,
      linewidth = 0.9
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey40"
    ) +
    labs(
      title = "Residuals vs fitted",
      x = "Fitted values",
      y = "Standardized residuals"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold")
    )
  
  
  # D. Scale-location
  
  p4 <- ggplot(
    diagnostic_data,
    aes(
      x = fitted,
      y = sqrt(abs(standardized_residuals))
    )
  ) +
    geom_point(
      color = "#4A83B8",
      alpha = 0.55,
      size = 1.8
    ) +
    geom_smooth(
      method = "loess",
      se = TRUE,
      color = "#D66F65",
      fill = "#D66F65",
      alpha = 0.15,
      linewidth = 0.9
    ) +
    labs(
      title = "Scale-location",
      x = "Fitted values",
      y = "√|Standardized residuals|"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold")
    )
  
  
  # Combine panels
  
  combined <- (p1 + p2) / (p3 + p4) +
    plot_annotation(
      title = paste(
        "VFdiff -",
        nombre_modelo
      ),
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 15
        )
      )
    )
  
  
  # Save PNG and TIFF
  
  save_figure_VFdiff(
    plot = combined,
    filename = paste0(
      "VFdiff_",
      nombre_modelo,
      "_diagnostics"
    ),
    folder = diagnostics_dir,
    width = 12,
    height = 9
  )
  
  combined
}


# Generate diagnostic figures

diagnosticos_modelo_1 <- crear_diagnosticos_VFdiff(
  modelo_VFdiff_1,
  "Model_1"
)

diagnosticos_modelo_2 <- crear_diagnosticos_VFdiff(
  modelo_VFdiff_2,
  "Model_2"
)

diagnosticos_modelo_3 <- crear_diagnosticos_VFdiff(
  modelo_VFdiff_3,
  "Model_3"
)

diagnosticos_modelo_4 <- crear_diagnosticos_VFdiff(
  modelo_VFdiff_4,
  "Model_4"
)


# ============================================================
# 11. EMM FIGURE 1
# DIALECT × LEXICAL STRESS
# ============================================================

plot_stress <- as.data.frame(
  summary(
    emmeans(
      modelo_VFdiff_3,
      ~ Dialect * Lexical_Stress
    ),
    infer = TRUE
  )
) %>%
  mutate(
    Lexical_Stress = factor(
      Lexical_Stress,
      levels = c("stressed", "unstressed")
    ),
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    )
  )


dodge_VFdiff <- position_dodge(
  width = 0.18
)


p_VFdiff_stress <- ggplot(
  plot_stress,
  aes(
    x = Lexical_Stress,
    y = emmean,
    color = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  
  geom_line(
    position = dodge_VFdiff,
    linewidth = 1.6
  ) +
  
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    position = dodge_VFdiff,
    width = 0.10,
    linewidth = 1.2
  ) +
  
  geom_point(
    position = dodge_VFdiff,
    size = 4.5
  ) +
  
  scale_color_manual(
    values = c(
      "AND" = "#4A83B8",
      "STG" = "#D66F65"
    )
  ) +
  
  scale_shape_manual(
    values = c(
      "AND" = 16,
      "STG" = 17
    )
  ) +
  
  labs(
    x = "Lexical stress",
    y = "VFdiff (dB)",
    color = "Dialect",
    shape = "Dialect"
  ) +
  
  theme_classic() +
  
  theme(
    axis.title = element_text(
      size = 15,
      face = "plain"
    ),
    axis.text = element_text(
      size = 13
    ),
    legend.title = element_text(
      size = 13,
      face = "plain"
    ),
    legend.text = element_text(
      size = 12
    ),
    axis.line = element_line(
      linewidth = 1.1
    ),
    axis.ticks = element_line(
      linewidth = 1
    ),
    legend.position = "right"
  )


print(p_VFdiff_stress)


# Save PNG and TIFF

save_figure_VFdiff(
  plot = p_VFdiff_stress,
  filename = "VFdiff_Dialect_Lexical_Stress",
  folder = posthoc_dir,
  width = 10,
  height = 5.5
)


# ============================================================
# 12. EMM FIGURE 2
# DIALECT × FOLLOWING VOWEL
# ============================================================

plot_vowel <- as.data.frame(
  summary(
    emmeans(
      modelo_VFdiff_4,
      ~ Dialect * Following_vowel
    ),
    infer = TRUE
  )
) %>%
  mutate(
    Following_vowel = factor(
      Following_vowel,
      levels = c("a", "e", "i", "o")
    ),
    Dialect = factor(
      Dialect,
      levels = c("AND", "STG")
    )
  )


p_VFdiff_vowel <- ggplot(
  plot_vowel,
  aes(
    x = Following_vowel,
    y = emmean,
    color = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  
  geom_line(
    position = dodge_VFdiff,
    linewidth = 1.6
  ) +
  
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    position = dodge_VFdiff,
    width = 0.10,
    linewidth = 1.2
  ) +
  
  geom_point(
    position = dodge_VFdiff,
    size = 4.5
  ) +
  
  scale_color_manual(
    values = c(
      "AND" = "#4A83B8",
      "STG" = "#D66F65"
    )
  ) +
  
  scale_shape_manual(
    values = c(
      "AND" = 16,
      "STG" = 17
    )
  ) +
  
  scale_x_discrete(
    labels = c(
      "a" = "/a/",
      "e" = "/e/",
      "i" = "/i/",
      "o" = "/o/"
    )
  ) +
  
  scale_y_continuous(
    limits = c(4, 16),
    breaks = seq(4, 16, by = 2)
  ) +
  
  labs(
    x = "Following vowel",
    y = "VFdiff (dB)",
    color = "Dialect",
    shape = "Dialect"
  ) +
  
  theme_classic() +
  
  theme(
    axis.title = element_text(
      size = 15,
      face = "plain"
    ),
    axis.text = element_text(
      size = 13
    ),
    legend.title = element_text(
      size = 13,
      face = "plain"
    ),
    legend.text = element_text(
      size = 12
    ),
    axis.line = element_line(
      linewidth = 1.1
    ),
    axis.ticks = element_line(
      linewidth = 1
    ),
    legend.position = "right"
  )


print(p_VFdiff_vowel)


# Save PNG and TIFF

save_figure_VFdiff(
  plot = p_VFdiff_vowel,
  filename = "VFdiff_Dialect_Following_Vowel",
  folder = posthoc_dir,
  width = 10,
  height = 5.5
)


# ============================================================
# 13. SAVE RESULTS
# ============================================================

write.csv(
  VFdiff_results,
  file = file.path(
    output_dir,
    "VFdiff_results.csv"
  ),
  row.names = FALSE,
  na = ""
)


# ============================================================
# 14. SAVE WORKSPACE
# ============================================================

save(
  datos_VFdiff,
  datos_VFdiff_4,
  
  modelo_VFdiff_1,
  modelo_VFdiff_2,
  modelo_VFdiff_3,
  modelo_VFdiff_4,
  
  results_model_1,
  results_model_2,
  results_model_3,
  results_model_4,
  
  VFdiff_results,
  
  emm_VFdiff_3,
  emm_VFdiff_4,
  
  emm_dialect_stress,
  emm_stress_dialect,
  emm_dialect_vowel,
  emm_vowel_dialect,
  
  posthoc_dialect_stress_raw,
  posthoc_dialect_stress_holm,
  posthoc_stress_dialect,
  posthoc_dialect_vowel_raw,
  posthoc_dialect_vowel_holm,
  posthoc_vowel_dialect,
  
  results_dialect_stress,
  results_stress_dialect,
  results_dialect_vowel,
  results_vowel_dialect,
  
  plot_stress,
  plot_vowel,
  
  p_VFdiff_stress,
  p_VFdiff_vowel,
  
  diagnosticos_modelo_1,
  diagnosticos_modelo_2,
  diagnosticos_modelo_3,
  diagnosticos_modelo_4,
  
  file = file.path(
    output_dir,
    "VFdiff_workspace.RData"
  )
)


# ============================================================
# 15. COMPLETION MESSAGE
# ============================================================

cat(
  "\nVFdiff ANALYSIS COMPLETED\n",
  "\nResults folder: ",
  normalizePath(output_dir),
  "\nCSV: VFdiff_results.csv",
  "\nWorkspace: VFdiff_workspace.RData",
  "\nDiagnostics: Diagnosticos/",
  "\nFigures: Post_hoc/",
  "\n",
  sep = ""
)

cat("\nSaved files:\n")

print(
  list.files(
    output_dir,
    recursive = TRUE
  )
)



# ============================================================
# NASALANCE
# ============================================================

# ============================================================
# 0. PACKAGES AND SETTINGS
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)
library(nortest)
library(patchwork)
library(performance)

# Type III contrasts
options(contrasts = c("contr.sum", "contr.poly"))

# Colors
color_AND <- "#4A83B8"
color_STG <- "#D66F65"

# ============================================================
# 1. DATA
# ============================================================

# Nasalance: only tokens included in the nasalance analysis
datos_Nasalance <- datos %>%
  filter(
    Nasalance_Included == 1,
    !is.na(Nasalance),
    !is.na(Dialect),
    !is.na(Word_Type),
    !is.na(Lexical_Stress),
    !is.na(Participant),
    !is.na(Word)
  ) %>%
  droplevels()

# Check sample
cat("\nNASALANCE DATASET\n")
cat("Tokens:", nrow(datos_Nasalance), "\n")
cat("Participants:", n_distinct(datos_Nasalance$Participant), "\n")
cat("Words:", n_distinct(datos_Nasalance$Word), "\n")
print(table(datos_Nasalance$Dialect))


# ============================================================
# 2. LMMs
# ============================================================

# MODEL 1: GENERAL DIALECT EFFECT

modelo_Nasalance_1 <- lmer(
  Nasalance ~ Dialect +
    (1 | Participant) +
    (1 | Word),
  data = datos_Nasalance,
  REML = TRUE,
  control = lmerControl(optimizer = "bobyqa")
)


# MODEL 2: DIALECT x WORD TYPE

modelo_Nasalance_2 <- lmer(
  Nasalance ~ Dialect * Word_Type +
    (1 | Participant) +
    (1 | Word),
  data = datos_Nasalance,
  REML = TRUE,
  control = lmerControl(optimizer = "bobyqa")
)


# MODEL 3: DIALECT x LEXICAL STRESS

modelo_Nasalance_3 <- lmer(
  Nasalance ~ Dialect * Lexical_Stress +
    (1 | Participant) +
    (1 | Word),
  data = datos_Nasalance,
  REML = TRUE,
  control = lmerControl(optimizer = "bobyqa")
)


# ============================================================
# 3. MODEL SUMMARIES AND TYPE III ANOVA
# ============================================================

cat("\n================ MODEL 1 ================\n")
print(summary(modelo_Nasalance_1))
print(anova(modelo_Nasalance_1, type = 3, ddf = "Satterthwaite"))

cat("\n================ MODEL 2 ================\n")
print(summary(modelo_Nasalance_2))
print(anova(modelo_Nasalance_2, type = 3, ddf = "Satterthwaite"))

cat("\n================ MODEL 3 ================\n")
print(summary(modelo_Nasalance_3))
print(anova(modelo_Nasalance_3, type = 3, ddf = "Satterthwaite"))


# ============================================================
# 4. RESIDUAL NORMALITY TESTS
# ============================================================

modelos_Nasalance <- list(
  Model_1 = modelo_Nasalance_1,
  Model_2 = modelo_Nasalance_2,
  Model_3 = modelo_Nasalance_3
)

diagnosticos_Nasalance <- lapply(
  names(modelos_Nasalance),
  function(model_name) {
    
    model <- modelos_Nasalance[[model_name]]
    residuos <- residuals(model)
    
    shapiro <- shapiro.test(residuos)
    lilliefors <- lillie.test(residuos)
    
    data.frame(
      Metric = "Nasalance",
      Model = model_name,
      Result_type = "Residual_normality",
      Shapiro_W = unname(shapiro$statistic),
      Shapiro_p = shapiro$p.value,
      Lilliefors_D = unname(lilliefors$statistic),
      Lilliefors_p = lilliefors$p.value
    )
  }
) %>%
  bind_rows()


# ============================================================
# 5. POST HOC: MODEL 3
# ============================================================

# 5.1 Dialect within each lexical stress condition

emm_Nasalance_3_dialect <- emmeans(
  modelo_Nasalance_3,
  ~ Dialect | Lexical_Stress
)

posthoc_Nasalance_dialect <- as.data.frame(
  summary(
    pairs(emm_Nasalance_3_dialect),
    adjust = "none"
  )
) %>%
  mutate(
    Metric = "Nasalance",
    Model = "Model_3",
    Result_type = "Posthoc_Dialect_by_LexicalStress",
    p_raw = p.value
  ) %>%
  mutate(
    pHolm = p.adjust(p_raw, method = "holm")
  )


# 5.2 Lexical stress within each dialect

emm_Nasalance_3_stress <- emmeans(
  modelo_Nasalance_3,
  ~ Lexical_Stress | Dialect
)

posthoc_Nasalance_stress <- as.data.frame(
  summary(
    pairs(emm_Nasalance_3_stress),
    adjust = "none"
  )
) %>%
  mutate(
    Metric = "Nasalance",
    Model = "Model_3",
    Result_type = "Posthoc_LexicalStress_by_Dialect",
    p_raw = p.value
  ) %>%
  mutate(
    pHolm = p.adjust(p_raw, method = "holm")
  )


cat("\nPOST HOC: DIALECT WITHIN LEXICAL STRESS\n")
print(posthoc_Nasalance_dialect)

cat("\nPOST HOC: LEXICAL STRESS WITHIN DIALECT\n")
print(posthoc_Nasalance_stress)


# ============================================================
# 6. FUNCTION TO EXTRACT MODEL RESULTS
# ============================================================

extract_Nasalance_results <- function(model, model_name) {
  
  # Fixed effects
  fixed <- as.data.frame(coef(summary(model)))
  
  fixed$Term <- rownames(fixed)
  rownames(fixed) <- NULL
  
  fixed <- fixed %>%
    rename(
      Estimate = Estimate,
      `Std. Error` = `Std. Error`,
      `t value` = `t value`,
      p = `Pr(>|t|)`
    ) %>%
    mutate(
      Metric = "Nasalance",
      Model = model_name,
      Result_type = "Fixed_effects"
    )
  
  
  # Type III ANOVA
  anova_results <- as.data.frame(
    anova(model, type = 3, ddf = "Satterthwaite")
  )
  
  anova_results$Term <- rownames(anova_results)
  rownames(anova_results) <- NULL
  
  anova_results <- anova_results %>%
    mutate(
      Metric = "Nasalance",
      Model = model_name,
      Result_type = "Type_III_ANOVA"
    )
  
  
  # Random effects
  random <- as.data.frame(VarCorr(model)) %>%
    mutate(
      Metric = "Nasalance",
      Model = model_name,
      Result_type = "Random_effects",
      Source = grp
    )
  
  
  # Sample information
  model_data <- model.frame(model)
  
  sample_info <- data.frame(
    Metric = "Nasalance",
    Model = model_name,
    Result_type = "Sample_information",
    N = nrow(model_data),
    Participants = n_distinct(model_data$Participant),
    Words = n_distinct(model_data$Word)
  )
  
  
  bind_rows(
    fixed,
    anova_results,
    random,
    sample_info
  )
}


# ============================================================
# 7. COMBINED RESULTS TABLE
# ============================================================

results_Nasalance <- bind_rows(
  
  extract_Nasalance_results(
    modelo_Nasalance_1,
    "Model_1"
  ),
  
  extract_Nasalance_results(
    modelo_Nasalance_2,
    "Model_2"
  ),
  
  extract_Nasalance_results(
    modelo_Nasalance_3,
    "Model_3"
  ),
  
  diagnosticos_Nasalance,
  
  posthoc_Nasalance_dialect,
  
  posthoc_Nasalance_stress
)


# ============================================================
# 8. OUTPUT FOLDERS
# ============================================================

output_dir <- "Nasalance"

diagnostics_dir <- file.path(
  output_dir,
  "diagnosticos"
)

posthoc_dir <- file.path(
  output_dir,
  "post_hoc"
)

dir.create(
  output_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  diagnostics_dir,
  showWarnings = FALSE,
  recursive = TRUE
)

dir.create(
  posthoc_dir,
  showWarnings = FALSE,
  recursive = TRUE
)


# ============================================================
# 9. SAVE COMBINED CSV
# ============================================================

write.csv(
  results_Nasalance,
  file = file.path(
    output_dir,
    "results_Nasalance.csv"
  ),
  row.names = FALSE,
  na = ""
)


# ============================================================
# 10. DIAGNOSTIC FIGURES: ONE COMBINED FIGURE PER LMM
# ============================================================

create_Nasalance_diagnostics <- function(model, model_name) {
  
  diagnostic_data <- data.frame(
    fitted = fitted(model),
    residuals = residuals(model)
  ) %>%
    mutate(
      standardized_residuals = as.numeric(
        scale(residuals)
      ),
      sqrt_abs_residuals = sqrt(
        abs(standardized_residuals)
      )
    )
  
  
  # Residuals vs fitted
  p1 <- ggplot(
    diagnostic_data,
    aes(x = fitted, y = residuals)
  ) +
    geom_point(
      color = color_AND,
      alpha = 0.65,
      size = 1.8
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      color = color_STG,
      linewidth = 0.9
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey35"
    ) +
    labs(
      title = "Residuals vs Fitted",
      x = "Fitted values",
      y = "Residuals"
    ) +
    theme_minimal(base_size = 12)
  
  
  # Normal Q-Q
  p2 <- ggplot(
    diagnostic_data,
    aes(sample = standardized_residuals)
  ) +
    stat_qq(
      color = color_AND,
      alpha = 0.7,
      size = 1.8
    ) +
    stat_qq_line(
      color = color_STG,
      linewidth = 0.9
    ) +
    labs(
      title = "Normal Q-Q",
      x = "Theoretical quantiles",
      y = "Standardized residuals"
    ) +
    theme_minimal(base_size = 12)
  
  
  # Histogram
  p3 <- ggplot(
    diagnostic_data,
    aes(x = residuals)
  ) +
    geom_histogram(
      aes(y = after_stat(density)),
      bins = 30,
      fill = color_AND,
      color = "white",
      alpha = 0.85
    ) +
    geom_density(
      color = color_STG,
      linewidth = 1
    ) +
    labs(
      title = "Residual distribution",
      x = "Residuals",
      y = "Density"
    ) +
    theme_minimal(base_size = 12)
  
  
  # Scale-Location
  p4 <- ggplot(
    diagnostic_data,
    aes(
      x = fitted,
      y = sqrt_abs_residuals
    )
  ) +
    geom_point(
      color = color_AND,
      alpha = 0.65,
      size = 1.8
    ) +
    geom_smooth(
      method = "loess",
      se = FALSE,
      color = color_STG,
      linewidth = 0.9
    ) +
    labs(
      title = "Scale-Location",
      x = "Fitted values",
      y = expression(sqrt("|Standardized residuals|"))
    ) +
    theme_minimal(base_size = 12)
  
  
  combined_figure <- (
    (p1 | p2) /
      (p3 | p4)
  ) +
    plot_annotation(
      title = paste(
        "Nasalance -",
        model_name
      ),
      theme = theme(
        plot.title = element_text(
          face = "bold",
          size = 16,
          hjust = 0.5
        )
      )
    )
  
  
  # PNG
  ggsave(
    filename = file.path(
      diagnostics_dir,
      paste0(
        "Nasalance_",
        model_name,
        "_diagnostics.png"
      )
    ),
    plot = combined_figure,
    width = 24,
    height = 18,
    units = "cm",
    dpi = 600,
    bg = "white"
  )
  
  
  # TIFF 600 dpi
  ggsave(
    filename = file.path(
      diagnostics_dir,
      paste0(
        "Nasalance_",
        model_name,
        "_diagnostics.tiff"
      )
    ),
    plot = combined_figure,
    device = "tiff",
    width = 24,
    height = 18,
    units = "cm",
    dpi = 600,
    compression = "lzw",
    bg = "white"
  )
  
  
  return(combined_figure)
}


# Generate diagnostic figures
figuras_diagnosticos_Nasalance <- lapply(
  names(modelos_Nasalance),
  function(model_name) {
    
    create_Nasalance_diagnostics(
      modelos_Nasalance[[model_name]],
      model_name
    )
  }
)

names(figuras_diagnosticos_Nasalance) <- names(modelos_Nasalance)


# ============================================================
# 11. POST HOC FIGURE: MODEL 3
# ============================================================

emm_Nasalance_plot <- as.data.frame(
  summary(
    emmeans(
      modelo_Nasalance_3,
      ~ Dialect * Lexical_Stress
    ),
    infer = c(TRUE, TRUE)
  )
)

figura_posthoc_Nasalance <- ggplot(
  emm_Nasalance_plot,
  aes(
    x = Lexical_Stress,
    y = emmean,
    color = Dialect,
    shape = Dialect,
    group = Dialect
  )
) +
  geom_line(
    linewidth = 0.9,
    position = position_dodge(width = 0.12)
  ) +
  geom_errorbar(
    aes(
      ymin = lower.CL,
      ymax = upper.CL
    ),
    width = 0.10,
    linewidth = 0.8,
    position = position_dodge(width = 0.12)
  ) +
  geom_point(
    size = 3.2,
    position = position_dodge(width = 0.12)
  ) +
  scale_color_manual(
    values = c(
      AND = color_AND,
      STG = color_STG
    )
  ) +
  scale_shape_manual(
    values = c(
      AND = 16,
      STG = 17
    )
  ) +
  labs(
    title = "Nasalance: Lexical Stress × Dialect",
    x = "Lexical stress",
    y = "Estimated marginal means (%)",
    color = "Dialect",
    shape = "Dialect"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      hjust = 0.5
    ),
    legend.position = "right"
  )


# PNG
ggsave(
  filename = file.path(
    posthoc_dir,
    "Nasalance_posthoc.png"
  ),
  plot = figura_posthoc_Nasalance,
  width = 18,
  height = 13,
  units = "cm",
  dpi = 600,
  bg = "white"
)


# TIFF 600 dpi
ggsave(
  filename = file.path(
    posthoc_dir,
    "Nasalance_posthoc.tiff"
  ),
  plot = figura_posthoc_Nasalance,
  device = "tiff",
  width = 18,
  height = 13,
  units = "cm",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)


# ============================================================
# 12. SAVE WORKSPACE
# ============================================================

save.image(
  file = file.path(
    output_dir,
    "Nasalance_workspace.RData"
  )
)


# ============================================================
# 13. CONFIRM SAVED FILES
# ============================================================

cat("\n============================================\n")
cat("NASALANCE ANALYSIS SAVED\n")
cat("============================================\n")

cat(
  "\nOutput directory:\n",
  normalizePath(output_dir),
  "\n"
)

cat("\nFiles saved:\n")
print(
  list.files(
    output_dir,
    recursive = TRUE
  )
)

