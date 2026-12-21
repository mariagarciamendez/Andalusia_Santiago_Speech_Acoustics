
# ============================================================
# ACOUSTIC DESCRIPTIVE STATISTICS
# Study of /s/: Andalusia vs. Santiago de Chile
# ============================================================


# ============================================================
# 1. LOAD PACKAGES
# ============================================================

library(dplyr)
library(tidyr)
library(readxl)
library(writexl)
library(ggplot2)


# ============================================================
# 2. IMPORT DATA
# ============================================================

archivo_excel <- file.choose()

datos <- read_excel(archivo_excel)

# Identify the folder containing the selected Excel file
carpeta_excel <- dirname(archivo_excel)

# Create an output folder next to the Excel file
carpeta_resultados <- file.path(
  carpeta_excel,
  "Resultados_descriptivos"
)

dir.create(
  carpeta_resultados,
  showWarnings = FALSE,
  recursive = TRUE
)

cat("\nExcel imported successfully.\n")
cat("Output folder:", carpeta_resultados, "\n")


# ============================================================
# 3. DEFINE THE GENERAL ACOUSTIC MEASURES
# ============================================================

metricas_generales <- c(
  "CoG",
  "Spectral_SD",
  "Skewness",
  "Kurtosis",
  "Duration",
  "VFdiff"
)


# ============================================================
# 4. DESCRIPTIVE STATISTICS: GENERAL MEASURES
# ============================================================

desc_generales <- datos %>%
  pivot_longer(
    cols = all_of(metricas_generales),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  group_by(Metric, Dialect) %>%
  summarise(
    n = sum(!is.na(Value)),
    Mean = mean(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    IQR = IQR(Value, na.rm = TRUE),
    W = shapiro.test(
      Value[!is.na(Value)]
    )$statistic,
    p = shapiro.test(
      Value[!is.na(Value)]
    )$p.value,
    .groups = "drop"
  )


# ============================================================
# 5. DESCRIPTIVE STATISTICS: NASALANCE
# Only observations marked as valid are included
# ============================================================

desc_nasalance <- datos %>%
  filter(Nasalance_Included == 1) %>%
  group_by(Dialect) %>%
  summarise(
    n = sum(!is.na(Nasalance)),
    Mean = mean(Nasalance, na.rm = TRUE),
    SD = sd(Nasalance, na.rm = TRUE),
    Median = median(Nasalance, na.rm = TRUE),
    IQR = IQR(Nasalance, na.rm = TRUE),
    W = shapiro.test(
      Nasalance[!is.na(Nasalance)]
    )$statistic,
    p = shapiro.test(
      Nasalance[!is.na(Nasalance)]
    )$p.value,
    .groups = "drop"
  ) %>%
  mutate(Metric = "Nasalance") %>%
  select(Metric, everything())


# ============================================================
# 6. COMBINE DESCRIPTIVE STATISTICS
# ============================================================

descriptivos <- bind_rows(
  desc_generales,
  desc_nasalance
)


# ============================================================
# 7. ORDER ACOUSTIC MEASURES
# ============================================================

orden_metricas <- c(
  "CoG",
  "Duration",
  "Kurtosis",
  "Skewness",
  "Spectral_SD",
  "VFdiff",
  "Nasalance"
)

descriptivos <- descriptivos %>%
  mutate(
    Metric = factor(
      Metric,
      levels = orden_metricas
    )
  ) %>%
  arrange(Metric, Dialect) %>%
  mutate(
    Metric = as.character(Metric)
  )


# ============================================================
# 8. DISPLAY RESULTS
# ============================================================

print(
  descriptivos,
  n = Inf,
  width = Inf
)


# ============================================================
# 9. EXPORT DESCRIPTIVE STATISTICS
# ============================================================

write.csv(
  descriptivos,
  file.path(
    carpeta_resultados,
    "descriptivos_acusticos.csv"
  ),
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

write_xlsx(
  descriptivos,
  file.path(
    carpeta_resultados,
    "descriptivos_acusticos.xlsx"
  )
)


# ============================================================
# 10. FIGURES: AND vs STG
# Clinical Linguistics & Phonetics
# ============================================================


# ------------------------------------------------------------
# 10.1. DIALECT COLOURS
# ------------------------------------------------------------

colores <- c(
  "AND" = "#D66F65",
  "STG" = "#4A83B8"
)


# ------------------------------------------------------------
# 10.2. ACOUSTIC MEASURES
# ------------------------------------------------------------

metricas <- c(
  "CoG",
  "Spectral_SD",
  "Skewness",
  "Kurtosis",
  "Duration",
  "VFdiff",
  "Nasalance"
)


# ------------------------------------------------------------
# 10.3. FIGURE OUTPUT FOLDER
# ------------------------------------------------------------

carpeta_figuras <- file.path(
  carpeta_resultados,
  "Figuras_metricas"
)

dir.create(
  carpeta_figuras,
  showWarnings = FALSE,
  recursive = TRUE
)


# Remove previous PNG and TIFF files to avoid retaining
# outdated figures

archivos_antiguos <- list.files(
  carpeta_figuras,
  pattern = "\\.(png|tiff)$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(archivos_antiguos) > 0) {
  file.remove(archivos_antiguos)
}


# ------------------------------------------------------------
# 10.4. GENERATE AND SAVE FIGURES
# ------------------------------------------------------------

for (metrica in metricas) {
  
  # Select valid observations
  datos_figura <- datos %>%
    filter(!is.na(.data[[metrica]]))
  
  # Nasalance: include only valid tokens
  if (metrica == "Nasalance") {
    datos_figura <- datos_figura %>%
      filter(Nasalance_Included == 1)
  }
  
  # Set dialect order
  datos_figura <- datos_figura %>%
    mutate(
      Dialect = factor(
        Dialect,
        levels = c("AND", "STG")
      )
    )
  
  # ----------------------------------------------------------
  # CREATE FIGURE
  # ----------------------------------------------------------
  
  figura <- ggplot(
    datos_figura,
    aes(
      x = Dialect,
      y = .data[[metrica]],
      fill = Dialect
    )
  ) +
    
    geom_boxplot(
      width = 0.55,
      outlier.shape = 16,
      outlier.size = 1.5,
      outlier.alpha = 0.7,
      colour = "black",
      linewidth = 0.5
    ) +
    
    scale_fill_manual(
      values = colores
    ) +
    
    labs(
      x = "Dialect",
      y = metrica
    ) +
    
    theme_classic() +
    
    theme(
      
      legend.position = "none",
      
      axis.title.x = element_text(
        size = 14,
        colour = "black"
      ),
      
      axis.title.y = element_text(
        size = 14,
        colour = "black"
      ),
      
      axis.text.x = element_text(
        size = 12,
        colour = "black"
      ),
      
      axis.text.y = element_text(
        size = 12,
        colour = "black"
      ),
      
      axis.line = element_line(
        colour = "black",
        linewidth = 0.6
      ),
      
      axis.ticks = element_line(
        colour = "black",
        linewidth = 0.6
      ),
      
      axis.ticks.length = grid::unit(2, "mm")
    )
  
  
  # ----------------------------------------------------------
  # DISPLAY FIGURE
  # ----------------------------------------------------------
  
  print(figura)
  
  
  # ----------------------------------------------------------
  # SAVE PNG: 600 DPI
  # ----------------------------------------------------------
  
  archivo_png <- file.path(
    carpeta_figuras,
    paste0(metrica, ".png")
  )
  
  ggsave(
    filename = archivo_png,
    plot = figura,
    width = 6,
    height = 5,
    units = "in",
    dpi = 600
  )
  
  
  # ----------------------------------------------------------
  # SAVE TIFF: 600 DPI, LZW COMPRESSION
  # ----------------------------------------------------------
  
  archivo_tiff <- file.path(
    carpeta_figuras,
    paste0(metrica, ".tiff")
  )
  
  ggsave(
    filename = archivo_tiff,
    plot = figura,
    width = 6,
    height = 5,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
}


# ============================================================
# 11. VERIFY FIGURE FILES
# ============================================================

archivos_generados <- list.files(
  carpeta_figuras,
  pattern = "\\.(png|tiff)$",
  full.names = TRUE,
  ignore.case = TRUE
)

cat("\n============================================\n")
cat("FIGURE EXPORT VERIFICATION\n")
cat("============================================\n")

cat(
  "Expected files: ",
  length(metricas) * 2,
  "\n"
)

cat(
  "Files generated: ",
  length(archivos_generados),
  "\n"
)

if (length(archivos_generados) == length(metricas) * 2) {
  
  cat("STATUS: All figures saved successfully.\n")
  
} else {
  
  warning(
    "Some figures may not have been saved correctly."
  )
  
}

print(archivos_generados)


# ============================================================
# 12. SAVE R WORKSPACE
# ============================================================

save.image(
  file = file.path(
    carpeta_resultados,
    "descriptivos_acusticos.RData"
  )
)


# ============================================================
# 13. FINAL SUMMARY
# ============================================================

cat("\n============================================\n")
cat("ANALYSIS COMPLETED\n")
cat("============================================\n")

cat(
  "Results folder:\n",
  carpeta_resultados,
  "\n\n"
)

cat("Descriptive statistics:\n")
cat("- descriptivos_acusticos.csv\n")
cat("- descriptivos_acusticos.xlsx\n\n")

cat("Figures:\n")
cat("- 7 PNG files (600 dpi)\n")
cat("- 7 TIFF files (600 dpi, LZW)\n\n")

cat("Workspace:\n")
cat("- descriptivos_acusticos.RData\n")

cat("\n============================================\n")
cat("END OF ANALYSIS\n")
cat("============================================\n")


