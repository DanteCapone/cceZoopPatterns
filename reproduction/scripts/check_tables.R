descriptions <- c("Potential temperature, top 20 m","Density, top 20 m","Oxygen saturation, top 20 m","Salinity, top 20 m",
  "Nitrite, top 20 m","First depth with nitrate >1 micromolar","Nitrate, top 20 m","Chlorophyll fluorescence, top 20 m",
  "First depth below 2 mL oxygen/L or depth of minimum","Depth of maximum fluorescence","Phosphate, top 20 m",
  "Silicate, top 20 m","Ammonium, top 20 m","Depth of maximum beam transmissometry","Maximum fluorescence",
  "Depth where density change first reaches 0.125","Fluorescence integrated to 1% PAR",
  "Day/night indicator","Distance from shore","Depth of 1% surface PAR, adjusted by cycle")
table_out(tibble(variable=environmental_variables,definition=descriptions,observed=colSums(!is.na(pca$input)),
  imputed=colSums(is.na(pca$input))),"TableS1")
table_out(scan_raw %>% filter(object_annotation_status=="validated") %>% count(object_annotation_category,name="validated_ROIs"),"TableS3")
table_out(correct_slopes %>% group_by(offshore_onshore) %>% summarise(n=n(),min=min(slope),median=median(slope),max=max(slope),.groups="drop"),"slope_overlap","corrected")
