# Convert EcoTaxa size measurements (mm) to individual carbon (µg C).
# This is the historical analysis's "feret" specification. Calanoids and
# three other copepod categories use inferred prosome length from ESD.
# Lavaniegos & Ohman (2007), doi:10.1016/j.pocean.2007.07.002
# Cornils et al. (2022), doi:10.1002/lom3.10495
individual_carbon <- function(objects) {
  carbon_copepod <- function(prosome_um) 10^(-6.76 + 2.512 * log10(prosome_um))
  objects %>% mutate(dryweight_C_ug = case_when(
    object_annotation_category == "Calanoida" ~ carbon_copepod((esd_mm / 1.2 - .038) * 1000),
    object_annotation_category %in% c("Harpacticoida", "Poecilostomatoida", "Eucalanidae") ~
      carbon_copepod((esd_mm / 1.2 - .031) * 1000),
    object_annotation_category == "Cyclopoida" ~ carbon_copepod(object_feret * 640),
    object_annotation_category %in% c("Euphausiacea", "Eumalacostraca") ~
      10^(-.473 + 3.174 * log10(1.04 * object_feret)),
    object_annotation_category == "Hydrozoa" ~ 20.47 * object_feret^.834,
    object_annotation_category == "Polychaeta" ~ 7.58 * object_feret^1.3848,
    object_annotation_category == "Ostracoda" ~ (17.072 * object_feret^2.545) * .398,
    object_annotation_category == "tetrazoid" ~ (.111 * object_feret^1.90) * .113 * 1000,
    object_annotation_category == "Salpida" ~ 1.49 * (1.001 * object_feret)^2,
    object_annotation_category == "Hyperiidea" ~ 10^(2.314 + 2.957 * log10(object_feret / 10)) * 1000 * .365,
    object_annotation_category == "Pteropoda" ~ 10^(1.469 + 3.102 * log10(object_feret)),
    object_annotation_category == "Doliolida" ~ .51 * (.963 * object_feret)^2.28,
    object_annotation_category == "Chaetognatha" ~ .0956 * object_feret^2.9093,
    object_annotation_category == "Oikopleuridae" ~ .49 * (38.8 * (.262 * object_feret)^2.574)^1.12,
    TRUE ~ NA_real_
  ))
}
