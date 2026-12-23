if (.Platform$OS.type == "windows") Sys.setlocale("LC_CTYPE", "English_United States.utf8")
options(stringsAsFactors = FALSE, warn = 1)
suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(patchwork)
})
set.seed(123)
manifest <- read.csv("data/inputs.csv")
legacy <- Sys.getenv("CCE_SOURCE_ROOT")
input <- function(name) {
  row <- match(name, manifest$file)
  if (is.na(row)) stop("Unregistered input: ", name)
  path <- if (nzchar(legacy)) file.path(legacy, manifest$historical_path[row]) else file.path("data/raw", name)
  if (!file.exists(path)) stop("Supply ", name, " as described in data/README.md")
  path
}
# Fail early if an export or curated table has changed version.
paths <- vapply(manifest$file,input,character(1))
hashes <- vapply(paths,function(path) digest::digest(file=path,algo="sha256"),character(1))
if(any(hashes!=manifest$sha256)) stop("Input checksum differs: ",paste(manifest$file[hashes!=manifest$sha256],collapse=", "))
for (dir in c("tables/baseline","tables/corrected","tables/sensitivity","figures/baseline","figures/corrected","figures/sensitivity")) dir.create(dir,recursive=TRUE,showWarnings=FALSE)
table_out <- function(x, name, version="baseline") write_csv(as.data.frame(x), file.path("tables",version,paste0(name,".csv")))
plot_out <- function(x, number, version="baseline", width=8, height=6) {
  artwork <- theme(axis.title=element_text(face="bold",size=10),
    axis.text=element_text(size=9),plot.subtitle=element_text(face="bold",size=10),plot.title=element_text(face="bold",size=11),
    strip.text=element_text(face="bold",size=9),legend.title=element_text(face="bold",size=9),
    legend.text=element_text(size=9))
  x <- if(inherits(x,"patchwork")) x & artwork else x + artwork
  ggsave(file.path("figures",version,paste0("Fig",number,".png")),x,width=width,height=height,
         units="in",dpi=600,device=ragg::agg_png,bg="white")
}
dir.create("documentation",showWarnings=FALSE)
grDevices::pdf(NULL)
theme_set(theme_classic(base_size=10))
cycle_cols <- c("1"="#7FB3D5","2"="#77DD77","3"="#FF6F61","T1"="#FFA07A","T2"="#B19CD9")
for (script in c("marker_functions","carbon_allometry","imaging_functions","01_inputs","phyto","02_spectra","03_richness","04_environment","check_tables","05_community","06_models","07_validation")) {
  message("Running ",script)
  source(file.path("scripts",paste0(script,".R")), encoding="UTF-8")
}
dev.off()
writeLines(trimws(capture.output(sessionInfo()),which="right"),"documentation/sessionInfo.txt")
