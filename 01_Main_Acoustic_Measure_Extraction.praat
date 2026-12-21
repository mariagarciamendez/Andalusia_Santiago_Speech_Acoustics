
# ============================================================
# EXTRACT ACOUSTIC MEASURES FOR /s/
#
# Audio:
#   Channel 1 = nasal
#   Channel 2 = oral
#
# TextGrid:
#   Tier 2 = vowels
#   Tier 3 = short /s/ (reference for following vowel)
#   Tier 4 = complete /s/ (duration and acoustic measurements)
#
# Measurements:
#   - Duration
#   - Mean /s/ intensity
#   - Mean following-vowel intensity
#   - Vowel-to-fricative intensity difference (VFdiff)
#   - CoG
#   - Spectral SD
#   - Skewness
#   - Kurtosis
#   - Oral and nasal RMS
#   - Nasalance
#
# Spectral measurements:
#   Central 80% of /s/
#   Intermediate spectral weighting: p = 2/3
# ============================================================


# ============================================================
# 1. CONFIGURATION
# ============================================================

tier_vocal = 2
tier_s_corta = 3
tier_s_completa = 4

porcentaje_recorte = 0.10
tolerancia = 0.001

# Spectral weighting
spectral_power = 2/3


# ============================================================
# 2. SELECT INPUT OBJECTS
# ============================================================

sound = selected ("Sound")
tg = selected ("TextGrid")

obj_name$ = selected$ ("Sound")
obj_name$ = right$ (obj_name$, length (obj_name$) - 6)


# ============================================================
# 3. SELECT OUTPUT FOLDER
# ============================================================

ruta_carpeta$ = chooseDirectory$ ("Select output folder")

if ruta_carpeta$ = ""
    appendInfoLine: "ERROR: no output folder selected."
    exitScript ()
endif

ruta_salida$ = ruta_carpeta$ + "/" + obj_name$ + "_medidas.txt"


# ============================================================
# 4. CHECK AUDIO AND TEXTGRID
# ============================================================

selectObject: sound
nCh = Get number of channels

if nCh <> 2
    appendInfoLine: "ERROR: audio must be stereo."
    exitScript ()
endif

selectObject: tg
nTiers = Get number of tiers

if tier_vocal > nTiers
    appendInfoLine: "ERROR: vowel tier does not exist."
    exitScript ()
endif

if tier_s_corta > nTiers
    appendInfoLine: "ERROR: short /s/ tier does not exist."
    exitScript ()
endif

if tier_s_completa > nTiers
    appendInfoLine: "ERROR: complete /s/ tier does not exist."
    exitScript ()
endif


# ============================================================
# 5. SEPARATE NASAL AND ORAL CHANNELS
# ============================================================

selectObject: sound
Extract one channel: 1
sound_nasal = selected ("Sound")

selectObject: sound
Extract one channel: 2
sound_oral = selected ("Sound")


# ============================================================
# 6. CREATE ORAL INTENSITY OBJECT
# ============================================================

selectObject: sound_oral
To Intensity: 80, 0, "yes"
intensity_oral = selected ("Intensity")


# ============================================================
# 7. COLLECT SHORT /s/ INTERVALS (TIER 3)
# ============================================================

selectObject: tg
nIntervals3 = Get number of intervals: tier_s_corta

nSeg3 = 0

for i from 1 to nIntervals3
    lbl$ = Get label of interval: tier_s_corta, i

    if lbl$ <> ""
        nSeg3 += 1
        seg3_label$[nSeg3] = lbl$
        seg3_xmin[nSeg3] = Get starting point: tier_s_corta, i
        seg3_xmax[nSeg3] = Get end point: tier_s_corta, i
    endif
endfor


# ============================================================
# 8. COLLECT COMPLETE /s/ INTERVALS (TIER 4)
# ============================================================

selectObject: tg
nIntervals4 = Get number of intervals: tier_s_completa

nSeg4 = 0

for i from 1 to nIntervals4
    lbl$ = Get label of interval: tier_s_completa, i

    if lbl$ <> ""
        nSeg4 += 1
        seg4_label$[nSeg4] = lbl$
        seg4_xmin[nSeg4] = Get starting point: tier_s_completa, i
        seg4_xmax[nSeg4] = Get end point: tier_s_completa, i
    endif
endfor


# ============================================================
# 9. CHECK TIER CORRESPONDENCE
# ============================================================

if nSeg3 <> nSeg4
    appendInfoLine: "ERROR: tiers 3 and 4 do not have the same number of non-empty annotations."
    appendInfoLine: "Tier 3 annotations: ", nSeg3
    appendInfoLine: "Tier 4 annotations: ", nSeg4
    removeObject: sound_nasal, sound_oral, intensity_oral
    exitScript ()
endif

if nSeg3 = 0
    appendInfoLine: "ERROR: no /s/ annotations found."
    removeObject: sound_nasal, sound_oral, intensity_oral
    exitScript ()
endif


# ============================================================
# 10. COLLECT VOWEL INTERVALS (TIER 2)
# ============================================================

selectObject: tg
nVocalIntervals = Get number of intervals: tier_vocal

nVocalSeg = 0

for i from 1 to nVocalIntervals
    vocal_lbl$ = Get label of interval: tier_vocal, i

    if vocal_lbl$ <> ""
        nVocalSeg += 1
        vocal_label$[nVocalSeg] = vocal_lbl$
        vocal_xmin_arr[nVocalSeg] = Get starting point: tier_vocal, i
        vocal_xmax_arr[nVocalSeg] = Get end point: tier_vocal, i
    endif
endfor


# ============================================================
# 11. CREATE RESULTS FILE
# ============================================================

cabecera$ = "etiqueta_id"
cabecera$ = cabecera$ + tab$ + "duracion_ms"
cabecera$ = cabecera$ + tab$ + "intensidad_s_db"
cabecera$ = cabecera$ + tab$ + "intensidad_vocal_db"
cabecera$ = cabecera$ + tab$ + "int_relativa_db"
cabecera$ = cabecera$ + tab$ + "cog_oral_hz"
cabecera$ = cabecera$ + tab$ + "sd_espectral_hz"
cabecera$ = cabecera$ + tab$ + "skew_espectral"
cabecera$ = cabecera$ + tab$ + "kurtosis_oral"
cabecera$ = cabecera$ + tab$ + "rms_oral"
cabecera$ = cabecera$ + tab$ + "rms_nasal"
cabecera$ = cabecera$ + tab$ + "nasalance_pct"
cabecera$ = cabecera$ + tab$ + "vocal"
cabecera$ = cabecera$ + tab$ + "t_inicio_s"
cabecera$ = cabecera$ + tab$ + "t_fin_s"

writeFile: ruta_salida$, cabecera$ + newline$


# ============================================================
# 12. MAIN EXTRACTION LOOP
# ============================================================

nResultados = 0
nConVocal = 0

for j from 1 to nSeg4

    etiqueta_id$ = seg4_label$[j]

    s_xmin = seg4_xmin[j]
    s_xmax = seg4_xmax[j]

    s3_xmax = seg3_xmax[j]

    dur_s = s_xmax - s_xmin


    # --------------------------------------------------------
    # 12.1. DURATION (COMPLETE /s/, TIER 4)
    # --------------------------------------------------------

    dur_ms = dur_s * 1000


    # --------------------------------------------------------
    # 12.2. MEAN /s/ INTENSITY (COMPLETE /s/, TIER 4)
    # --------------------------------------------------------

    selectObject: intensity_oral
    int_s = Get mean: s_xmin, s_xmax, "energy"


    # --------------------------------------------------------
    # 12.3. IDENTIFY FOLLOWING VOWEL (TIER 2)
    # --------------------------------------------------------

    vocal$ = ""
    int_v_str$ = "NA"
    int_rel_str$ = "NA"

    vocal_xmin = 0
    vocal_xmax = 0
    vocal_idx = 0

    for v from 1 to nVocalSeg
        if vocal_idx = 0
            if vocal_xmin_arr[v] >= s3_xmax - tolerancia
                vocal_idx = v
            endif
        endif
    endfor

    if vocal_idx > 0

        vocal$ = vocal_label$[vocal_idx]
        vocal_xmin = vocal_xmin_arr[vocal_idx]
        vocal_xmax = vocal_xmax_arr[vocal_idx]

        selectObject: intensity_oral
        int_v = Get mean: vocal_xmin, vocal_xmax, "energy"

        int_rel = int_v - int_s

        int_v_str$ = fixed$ (int_v, 4)
        int_rel_str$ = fixed$ (int_rel, 2)

        nConVocal += 1

    endif


    # --------------------------------------------------------
    # 12.4. CENTRAL 80% OF /s/
    # --------------------------------------------------------

    central_xmin = s_xmin + dur_s * porcentaje_recorte
    central_xmax = s_xmax - dur_s * porcentaje_recorte

    if central_xmax <= central_xmin
        appendInfoLine: "ERROR: segment too short in annotation ", j
        removeObject: sound_nasal, sound_oral, intensity_oral
        exitScript ()
    endif


    # --------------------------------------------------------
    # 12.5. EXTRACT CENTRAL 80% OF ORAL SIGNAL
    # --------------------------------------------------------

    selectObject: sound_oral
    Extract part: central_xmin, central_xmax, "Hamming", 1.0, "no"
    part_oral = selected ("Sound")

    To Spectrum: "yes"
    spec = selected ("Spectrum")


    # --------------------------------------------------------
    # 12.6. SPECTRAL MOMENTS (p = 2/3)
    # --------------------------------------------------------

    selectObject: spec
    cog = Get centre of gravity: spectral_power

    selectObject: spec
    sd_spec_val = Get standard deviation: spectral_power

    selectObject: spec
    skew_spec_val = Get skewness: spectral_power

    selectObject: spec
    kurt = Get kurtosis: spectral_power

    removeObject: part_oral, spec


    # --------------------------------------------------------
    # 12.7. ORAL AND NASAL RMS (CENTRAL 80%)
    # --------------------------------------------------------

    selectObject: sound_nasal
    rms_nasal = Get root-mean-square: central_xmin, central_xmax

    selectObject: sound_oral
    rms_oral = Get root-mean-square: central_xmin, central_xmax


    # --------------------------------------------------------
    # 12.8. RMS-BASED NASALANCE
    # --------------------------------------------------------

    if (rms_nasal + rms_oral) > 0
        rmsNasalance = rms_nasal / (rms_nasal + rms_oral) * 100
        nas_str$ = fixed$ (rmsNasalance, 2)
    else
        nas_str$ = "NA"
    endif


    # --------------------------------------------------------
    # 12.9. WRITE RESULTS
    # --------------------------------------------------------

    linea$ = etiqueta_id$
    linea$ = linea$ + tab$ + fixed$ (dur_ms, 3)
    linea$ = linea$ + tab$ + fixed$ (int_s, 4)
    linea$ = linea$ + tab$ + int_v_str$
    linea$ = linea$ + tab$ + int_rel_str$
    linea$ = linea$ + tab$ + fixed$ (cog, 4)
    linea$ = linea$ + tab$ + fixed$ (sd_spec_val, 2)
    linea$ = linea$ + tab$ + fixed$ (skew_spec_val, 4)
    linea$ = linea$ + tab$ + fixed$ (kurt, 4)
    linea$ = linea$ + tab$ + fixed$ (rms_oral, 8)
    linea$ = linea$ + tab$ + fixed$ (rms_nasal, 8)
    linea$ = linea$ + tab$ + nas_str$
    linea$ = linea$ + tab$ + vocal$
    linea$ = linea$ + tab$ + fixed$ (s_xmin, 6)
    linea$ = linea$ + tab$ + fixed$ (s_xmax, 6)

    appendFile: ruta_salida$, linea$ + newline$

    nResultados += 1

endfor


# ============================================================
# 13. SUMMARY
# ============================================================

appendInfoLine: ""
appendInfoLine: "Results saved to: ", ruta_salida$
appendInfoLine: "Processed /s/ segments: ", nResultados
appendInfoLine: "With identified following vowel: ", nConVocal, "/", nResultados
appendInfoLine: "Without identified following vowel: ", nResultados - nConVocal

removeObject: sound_nasal, sound_oral, intensity_oral
