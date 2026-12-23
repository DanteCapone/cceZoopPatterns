# Fit the multinomial model in ALR coordinates, then report coefficients relative
# to the geometric mean of the taxa included in this particular response matrix.
fit_fido <- function(Y,md,formula) {
  X <- t(model.matrix(formula,md)); colnames(X) <- md$Sample_ID
  stopifnot(identical(colnames(Y),colnames(X)),all(colSums(Y)>0))
  D <- nrow(Y); Q <- nrow(X); G <- cbind(diag(D-1),-1)
  prior <- fido::pibble(NULL,X,D+3,matrix(0,D-1,Q),20*diag(Q),3*tcrossprod(G),n_samples=2000,ncores=1)
  prior <- fido::to_clr(prior)
  fido::names_covariates(prior) <- rownames(X)
  prior$Y <- Y
  fit <- fido::refit(prior,pars="Lambda",ncores=1,optim_method="lbfgs",jitter=1e-5)
  method <- "historical L-BFGS"
  if(fit$iter!=2000L) {
    method <- "L-BFGS from smoothed observed ALR, tighter gradient tolerance"
    initial <- sweep(log(Y[-D,,drop=FALSE]+.5),2,log(Y[D,]+.5),"-")
    fit <- fido::refit(prior,pars="Lambda",init=initial,ncores=1,eps_g=1e-7,optim_method="lbfgs",jitter=1e-5)
  }
  if(fit$iter!=2000L) return(tibble(taxon=rownames(Y),mean=NA_real_,lo=NA_real_,q25=NA_real_,q75=NA_real_,hi=NA_real_,
    n=ncol(Y),taxa=D,design_rows=Q,design_rank=qr(t(X))$rank,draws=0L,method="Laplace approximation failed"))
  post <- fit$Lambda
  stopifnot(dim(post)[3]==2000, max(abs(colSums(post[,,1])))<1e-6)
  z <- post[,match("slope",rownames(X)),,drop=FALSE]; dim(z) <- c(D,dim(post)[3])
  q <- t(apply(z,1,quantile,probs=c(.025,.25,.75,.975)))
  tibble(taxon=rownames(Y),mean=rowMeans(z),lo=q[,1],q25=q[,2],q75=q[,3],hi=q[,4],
    n=ncol(Y),taxa=D,design_rows=Q,design_rank=qr(t(X))$rank,draws=ncol(z),method=method)
}
plot_fido_by_taxon <- function(results, marker_name, selected_only) {

  if (is.null(results)) {
    return(NULL)
  }

  posterior_summary_all <- results$posterior_summary_all
  taxonomy <- results$taxonomy

  slope_df <- posterior_summary_all %>%
    filter(covariate == "slope") %>%
    mutate(
      taxa_name = str_remove(coord, "^clr_"),
      taxa_name = case_when(
        taxa_name == "Pleuromamma abdominalis edentata" ~ "Pleuromamma a. edentata",
        TRUE ~ taxa_name
      ),
      sig95 = sign(p2.5) == sign(p97.5)
    ) %>%
    filter(!is.na(taxa_name) & taxa_name != "" & taxa_name != "NA")

  taxa_keep <- slope_df %>%
    filter(sig95) %>%
    distinct(taxa_name) %>%
    pull(taxa_name)

  # Keep taxa that are 95% credible in at least one size class, but plot all sizes for those taxa
  sig_results <- slope_df %>%
    filter(!selected_only | taxa_name %in% taxa_keep)

  if (nrow(sig_results) == 0) {
    return(NULL)
  }

  # Sort taxa by mean value in largest size class (1-2 mm)
  taxa_order <- sig_results %>%
    filter(size == "1-2 mm") %>%
    arrange(desc(mean)) %>%
    pull(taxa_name)

  if (length(taxa_order) == 0) {
    taxa_order <- sig_results %>%
      group_by(taxa_name) %>%
      summarise(mean_all = mean(mean, na.rm = TRUE), .groups = "drop") %>%
      arrange(desc(mean_all)) %>%
      pull(taxa_name)
  }

  sig_results <- sig_results %>%
    mutate(taxa_name = factor(taxa_name, levels = taxa_order))

  pd <- position_dodge2(width = 0.8, preserve = "single")

  abbreviate_taxa <- function(x) {
    vapply(as.character(x), function(xx) {
      parts <- strsplit(xx, " ", fixed = TRUE)[[1]]
      if (length(parts) < 2) {
        return(xx)
      }
      genus <- parts[1]
      rest <- paste(parts[-1], collapse = " ")
      if (genus != "Pleuromamma") {
        return(xx)
      }
      paste0("Pleur. ", rest)
    }, character(1))
  }

  taxa_label_map <- setNames(
    abbreviate_taxa(levels(sig_results$taxa_name)),
    levels(sig_results$taxa_name)
  )

  darken_hex <- function(hex, amount = 0.45) {
    out <- rep(NA_character_, length(hex))
    ok <- !is.na(hex) & nzchar(hex)
    if (!any(ok)) {
      return(out)
    }

    rgb <- tryCatch(
      grDevices::col2rgb(hex[ok]) / 255,
      error = function(e) NULL
    )
    if (is.null(rgb)) {
      return(out)
    }

    rgb <- rgb * (1 - amount)
    rgb[rgb < 0] <- 0
    out[ok] <- grDevices::rgb(rgb[1, ], rgb[2, ], rgb[3, ])
    out
  }

  # Create color palette specific to marker - map related taxa to same colors across markers
  if (marker_name == "COI") {
    taxa_color_map <- c(
"Euphausia pacifica" = "#e377c2",

"Calanus pacificus" = "#1f77b4",

"Clausocalanus furcatus" = "#ff7f0e",
"Clausocalanus lividus" = "#cc650b",
"Clausocalanus pergens" = "#ff9f4d",
"Unidentified Clausocalanus" = "#b35006",

"Pleuromamma abdominalis" = "#17becf",
"Pleuromamma abdominalis edentata" = "#0f8793",
"Pleuromamma borealis" = "#6fd5e3",

"Ctenocalanus vanus" = "#9467bd",
"Eucalanus californicus" = "#f7b6d2",
"Candacia bipinnata" = "#7b4173",
"Rhincalanus nasutus" = "#8c6d31",
"Mecynocera clausi" = "#bcbd22",
"Oncaea scottodicarloi" = "#aec7e8",

"Ditrichocorycaeus anglicus" = "#ffbb78",
"Unidentified Acartia" = "#d62728",
"Evadne spinifera" = "#98df8a",
"Scolecithricella dentata" = "#dbdb8d",
"Rosacea cymbiformis" = "#9edae5",

"Unidentified Sagitta" = "#2ca25f",
"Pseudosagitta lyra" = "#66c2a4",

"Muggiaea atlantica" = "#393b79",
"Paraeuchaeta rubra" = "#637939",
"Thysanoessa raschii" = "#843c39",
"Nematoscelis difficilis" = "#3182bd",
"Sphaeronectes koellikeri" = "#756bb1",
"Forskalia contorta" = "#e6550d"
)


  } else {
    taxa_color_map <- c(
"Euphausia" = "#e377c2",
"Calanus" = "#1f77b4",

"Pleuromamma" = "#17becf",
"Clausocalanus" = "#ff7f0e",
"Ctenocalanus" = "#9467bd",
"Eucalanus" = "#f7b6d2",
"Candacia" = "#7b4173",
"Rhincalanus" = "#8c6d31",
"Mecynocera" = "#bcbd22",
"Oncaea" = "#aec7e8",
"Acartia" = "#d62728",

"Sagitta" = "#2ca25f",

"Neocalanus" = "#3182bd",
"Oithona" = "#dbdb8d",
"Calocalanus" = "#ffbb78",
"Paracalanus" = "#c49c94",
"Metridia" = "#756bb1",
"Scolecithricella" = "#98df8a",
"Tomopteris" = "#e6550d",
"Pseudocalanus" = "#7f7f7f",
"Oikopleura" = "#393b79",
"Euaugaptilus" = "#9edae5",
"Erythrops" = "#8dd3c7",
"Pegea" = "#fb8072",
"Collophidium" = "#80b1d3",
"Byrathis" = "#b3de69",
"Procyttarium" = "#fccde5",
"Subeucalanus" = "#bebada",
"Corolla" = "#fdb462"
)
  }

  taxa_levels <- levels(sig_results$taxa_name)
  mapped_levels <- intersect(names(taxa_color_map), taxa_levels)
  unmapped_levels <- setdiff(taxa_levels, names(taxa_color_map))

  mapped_colors <- taxa_color_map[mapped_levels]
  unmapped_colors <- if (length(unmapped_levels) == 0) {
    character(0)
  } else {
    scales::hue_pal()(length(unmapped_levels))
  }
  if (length(unmapped_levels) > 0) {
    names(unmapped_colors) <- unmapped_levels
  }

  taxa_colors <- c(mapped_colors, unmapped_colors)

  sig_results <- sig_results %>%
    mutate(
      fill_base = unname(taxa_colors[as.character(taxa_name)]),
      fill_base = if_else(is.na(fill_base) | fill_base == "", "#808080", fill_base),
      fill_sig95 = if_else(sig95, darken_hex(fill_base), fill_base)
    )

  # Plot: x = taxa (sorted), y = mean, shape by size fraction, colored by taxon
  p <- ggplot(sig_results, aes(y = mean, x = taxa_name, color = taxa_name, fill = fill_sig95, shape = size, group = size)) +
    geom_hline(yintercept = 0, color = "black", alpha = 0.5, linewidth = 1) +
    # 95% credible interval (p2.5 to p97.5) - lighter shading
    geom_linerange(aes(ymin = p2.5, ymax = p97.5, group = size, color = taxa_name),
                   linewidth = 6, alpha = 0.2,
                   position = pd) +
    # 50% credible interval (p25 to p75) - darker shading, same color as point
    geom_linerange(aes(ymin = p25, ymax = p75, group = size, color = taxa_name),
                   linewidth = 6, alpha = 0.5,
                   position = pd) +
    geom_point(aes(group = size), size = 2.6, alpha = 1, color = "black", stroke = 0.8, position = pd) +
    scale_color_manual(values = taxa_colors, guide = "none") +
    scale_fill_identity(guide = "none") +
    scale_shape_manual(values = c(21, 24, 22), name = "Size Fraction") +
    scale_x_discrete(labels = taxa_label_map) +
    labs(
      title = paste(marker_name),
      y = "Centered Log-Ratio with NBSS slope",
      x = NULL
    ) +
    theme_minimal(base_size = 8) +
    theme(
      axis.text.x = element_text(size = 11, angle = 30, hjust = 1, face = "italic"),
      axis.text.y = element_text(size = 9),
      axis.title.y = element_text(size = 11),
      legend.position = "right",
      legend.text = element_text(size = 9),
      legend.title = element_text(size = 9, face = "bold")
    )

  return(p)
}

coef_plot <- function(d,selected_only=FALSE) {
  panels <- lapply(c("coi","18s"),function(m) {
    x <- filter(d,marker==m,is.finite(lo),is.finite(hi)) %>% transmute(covariate="slope",
       coord=taxon,size,mean,p2.5=lo,p97.5=hi,p25=q25,p75=q75)
    plot_fido_by_taxon(list(posterior_summary_all=x),toupper(m),selected_only)
  })
  wrap_plots(panels,ncol=1,guides="collect") & theme(legend.position="bottom")
}
for (subset_name in c("top","all")) {
  baseline <- imap_dfr(rebuilt,function(b,m) {
    a <- read.csv(input(paste0("fido_nbss_",m,"_",subset_name,"_taxa_posterior_summary.csv")),check.names=FALSE)
    filter(a,covariate=="slope") %>% transmute(marker=m,taxon=sub("^clr_","",coord),size,
      mean,lo=p2.5,hi=p97.5,q25=p25,q75=p75)
  })
  num <- if(subset_name=="top") "7" else "S17"
  table_out(baseline,paste0("Fig",num,"_archived_posterior"))
  plot_out(coef_plot(baseline,subset_name=="all"),num,width=12,height=8)
  result <- list()
  for(m in names(rebuilt)) {
    counts <- as(otu_table(rebuilt[[m]]$grouped),"matrix")
    historical_taxa <- unique(baseline$taxon[baseline$marker==m])
    selected <- if(subset_name=="top") simper_taxa[[m]] else rownames(counts)[apply(counts,1,max)>3]
    for (spec in c("historical","slope_only","slope_pc1")) {
      keep <- if(spec=="historical") historical_taxa else selected
      A <- counts[rownames(counts) %in% keep,,drop=FALSE]
      set.seed(899)
      for (size in c(.2,.5,1)) {
        slopes <- if(spec=="historical") base_slopes else correct_slopes
        md <- metadata %>% filter(size_fraction_numeric==size,Sample_ID %in% colnames(A)) %>%
          inner_join(select(slopes,Sample_ID_short,slope),by="Sample_ID_short") %>%
          drop_na(slope,PC1,day_night_0_1) %>% arrange(Sample_ID_short)
        stopifnot(!anyDuplicated(md$Sample_ID_short))
        formula <- switch(spec,historical=~slope+PC1+max_size+day_night_0_1,slope_only=~slope,slope_pc1=~slope+PC1)
        message("fido ",subset_name," ",m," ",spec," ",size)
        rows <- fit_fido(A[,md$Sample_ID,drop=FALSE],md,formula)
        result[[length(result)+1L]] <- mutate(rows,marker=m,specification=spec,size=unname(size_title[as.character(size)]),
                                               requested_taxa=length(keep))
      }
    }
  }
  result <- bind_rows(result)
  table_out(result,paste0("Fig",num,"_refits"),"sensitivity")
  plot_out(coef_plot(filter(result,specification=="slope_pc1"),subset_name=="all"),num,"sensitivity",12,8)
}
