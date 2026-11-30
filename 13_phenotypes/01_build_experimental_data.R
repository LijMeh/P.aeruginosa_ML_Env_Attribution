# ============================================================================
# Build the experimental strain table and strain tree for the phenotype analysis (Fig 4)
# ============================================================================
# Experimental strain library: build the processed phenotype table and the strain tree used for the phenotype analysis
# (Fig 4).
# Strain filters (all must hold): Clade A strains, one strain per epidemic-strain serotype, strains that are tips of the
# Parsnp tree, Environment assigned from the isolation Source (strains from other sources removed), growth-curve fit present
# with a nonzero growth rate.
#
# Inputs (under 00_data/Phenotypes/):
#   parsnp_out/parsnp_branchUpdate.tree   Parsnp tree made by 00_build_tree.sh, outgroup PA7.fasta
#   strain_library_metadata.csv           library metadata, semicolon-separated
#   strain_library_clades.csv             Library_ID, Clade
#   Long_Growth_Curves_gc_fits.rds        growthcurver fits, one well per strain; produced by the growth-curve
#                                         processing of the same strain library, an external step
# Outputs (under 00_data/Phenotypes/):
#   strain_flow.csv, experimental_metadata.csv, experimental_tree.rds, environment_counts.csv,
#   phenotype_coverage.csv, source_to_environment_counts.csv
# Usage (from the repository root): ENV_ATTRIBUTION_DATA set; packages dplyr, stringr, readr, ape
#   Rscript 13_phenotypes/01_build_experimental_data.R
# ============================================================================

# ============================================================================
# Load Libraries and Set Paths
# ============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
  library(readr)
  library(ape)
})

source(here::here("00_R_configs", "config.R"))

U <- paste0(data_here("00_data", "Phenotypes"), "/")
GC <- paste0(U, "Long_Growth_Curves_gc_fits.rds")
OUT <- U

# ---- Helpers and output buffer ----
# step(label, n) prints a labelled strain count and appends it to `flow`, which is written to strain_flow.csv at the end.
flow <- list()

step <- function(label, n) {
  flow[[length(flow) + 1]] <<- tibble(step = label, strains = n)
  cat(sprintf("%-62s %d\n", label, n))
}

# ============================================================================
# Load Data
# ============================================================================

# ---- Parsnp tree ----
# Parsnp tree rooted on the PA7 outgroup (names are cleaned of quotes first).
tree0 <- read.tree(paste0(U, "parsnp_out/parsnp_branchUpdate.tree"))
tree0$tip.label <- gsub("'", "", tree0$tip.label)   # harvesttools writes tip names in single quotes
tree0 <- root(tree0, outgroup = "PA7.fasta", resolve.root = TRUE)

# ---- Library metadata ----
# Library metadata (semicolon-separated); the first column is renamed 'row'. Spaces in column names become dots.
dat <- read.csv2(paste0(U, "strain_library_metadata.csv"), check.names = FALSE, stringsAsFactors = FALSE)
names(dat) <- gsub(" ", ".", names(dat))   # read.csv2 default column names ("Original ID" -> Original.ID)
names(dat)[1] <- "row"

# ---- Clades and growth fits ----
# Clade assignment per library strain (one row per Library_ID); growth-curve fits from the external growth-curve processing.
cladeData <- read.csv(paste0(U, "strain_library_clades.csv")) %>%
  select(Library_ID, Clade) %>%
  distinct(Library_ID, .keep_all = TRUE)

gc_fits <- readRDS(GC)

step("metadata rows (working library file)", nrow(dat))
step("tips in the Parsnp tree (pruned to the final strains below)", length(tree0$tip.label))

# ---- Name harmonisation ----
# clean_name(): harmonises strain names so tree tip labels and metadata Original.IDs can be matched
# (drops '.fasta', turns '=' into '_', drops parentheses/slash text and ' grande colonie', removes whitespace, '-' and '.', upper-cases).
clean_name <- function(x)
  x %>%
    gsub(".fasta", "", .) %>%
    gsub(" = ", "_", .) %>%
    gsub("=", "_", .) %>%
    gsub("/|\\(.*\\)| grande colonie", "", .) %>%
    gsub("\\s+|-|\\.", "", .) %>%
    toupper()

# ============================================================================
# Clade A, One of Each Epidemic Serotype
# ============================================================================

# Clade A = strains listed as Clade A in the clade table, plus every strain whose Original.ID starts with 'JD'.
A <- dat %>%
  left_join(cladeData, by = "Library_ID") %>%
  mutate(Clade = if_else(str_starts(Original.ID, "JD"), "Clade A", Clade)) %>%
  filter(Clade == "Clade A")

step("Clade A (Clade table + all JD strains)", nrow(A))

# Of the strains with Serotype 'Epidemic Strain A' or 'Epidemic Strain B', keep only the first row of each; all other strains are kept.
A <- A %>%
  group_by(Serotype) %>%
  filter(!(Serotype %in% c("Epidemic Strain B", "Epidemic Strain A")) | row_number() == 1) %>%
  ungroup()

step("after keeping one strain per epidemic-strain serotype", nrow(A))

# ============================================================================
# Match to Tree
# ============================================================================

# Strains present both in the metadata and as tips of the tree (compared by cleaned name); the tree is pruned to them.
overlap <- intersect(clean_name(tree0$tip.label), clean_name(A$Original.ID))

step("Clade A strains that are tips of the tree", length(overlap))

tree1 <- drop.tip(tree0, tree0$tip.label[!clean_name(tree0$tip.label) %in% overlap])

# ============================================================================
# Environment Categories
# ============================================================================

# Map the isolation Source to a coarse Environment category broadly supported in the paper. Sources not listed below are labelled 'Excluded' and removed.
# (The 'Non-CF Human Infection' group is labelled 'Acute Human Infection' in Fig 4.)
M <- A %>%
  filter(clean_name(Original.ID) %in% overlap) %>%
  mutate(Env = case_when(
    Source %in% c("Cf-Patient", "Sputum") ~ "Cystic Fibrosis",
    Source %in% c("Wound", "Leg Ulcer", "Burn", "Pressure Sore", "Pleural Fluid", "Blood", "Ear", "Urine", "Surgical Bandage", "Clinical Non Cf", "Faeces", "Human") ~ "Non-CF Human Infection",
    Source %in% c("Cenote Water", "Sea Water (Coastal)", "Sea Water (Open Ocean)", "Swimming Pool Water", "River Water", "Shallow Well Water", "Golf Course Pond", "Soil", "Soil/Water") ~ "Environmental",
    TRUE ~ "Excluded"
  ))

# Record which Sources fall into which Environment category.
write_csv(
  M %>% filter(Env != "Excluded") %>% count(Source, Env, name = "n") %>% arrange(Env, desc(n)),
  paste0(OUT, "source_to_environment_counts.csv")
)

step("with a source outside the three environment groups (excluded)", sum(M$Env == "Excluded"))

# ============================================================================
# Growth Fits, Then Final Filters
# ============================================================================

# ---- Join growth fits ----
# Join the growth-curve fits (growthcurver; r = growth rate) by Library_ID.
# Keep strains from the environment groups broadly supported in the paper (not Excluded) and a growth fit with a nonzero growth rate r.
M <- M %>% left_join(gc_fits, by = c("Library_ID" = "strain"))

step("after joining growth fits (rows)", nrow(M))
step("  strains with a growth fit row", sum(!is.na(M$r)))

# ---- Filter strains ----
F <- M %>%
  filter(Env != "Excluded")

step("after removing excluded strains", nrow(F))

F <- F %>%
  filter(!is.na(r)) %>%
  filter(r != 0)

step("after removing missing or zero growth rate (analysed strains)", nrow(F))

# treeNames = cleaned strain name used to match tips.
F <- F %>% mutate(treeNames = clean_name(Original.ID))

# ---- Final tree ----
# Prune the tree to the analysed strains and give its tips the cleaned names.
tree2 <- drop.tip(tree1, tree1$tip.label[!clean_name(tree1$tip.label) %in% F$treeNames])
tree2$tip.label <- clean_name(tree2$tip.label)

step("tips in the final tree", length(tree2$tip.label))

# ---- Phylogenetic clusters ----
# phylogenetic clusters (average linkage on cophenetic distance, k = 5); used by the PERMDISP check on phylogenetic groups
# Cluster id per strain is stored in F$cluster.
hc <- hclust(as.dist(cophenetic(tree2)), method = "average")
cl <- cutree(hc, k = 5)
F$cluster <- cl[match(F$treeNames, names(cl))]

# ---- Display names and columns kept ----
# The three phenotypes analysed in the paper: ecr.n = elastase production, bfrac = biofilm fraction, r = growth rate.
# Only the strain identifiers, Environment, the phylogenetic cluster and the phenotypes are kept.
F <- F %>%
  rename(
    `Elastase Production` = ecr.n,
    `Biofilm Fraction` = bfrac,
    `Growth Rate` = r
  ) %>%
  select(
    any_of(c("Library_ID", "Original.ID", "Genome", "Source", "Env", "treeNames", "cluster")),
    `Elastase Production`, `Biofilm Fraction`, `Growth Rate`
  )

# ---- Coverage of the Fig 4 phenotypes ----
# Coverage of the phenotypes shown in Fig 4: non-missing values per phenotype and the number of strains with them.
cols <- c("Elastase Production", "Biofilm Fraction", "Growth Rate")

cov <- tibble(
  phenotype = cols,
  n_nonmissing = sapply(cols, function(c) sum(!is.na(F[[c]]))),
  n_strains = nrow(F)
)

print(as.data.frame(cov))

step("complete cases for the Fig 4 phenotypes", sum(complete.cases(F[, cols])))

# ---- Strains per environment ----
# Report strains per Environment category.
cat("\nFinal strains by environment (Fig 4 labels the second group 'Acute Human Infection'):\n")
print(as.data.frame(F %>% count(Env)))

# ============================================================================
# Write Outputs
# ============================================================================

write_csv(bind_rows(flow), paste0(OUT, "strain_flow.csv"))
write_csv(F %>% count(Env, name = "n"), paste0(OUT, "environment_counts.csv"))
write_csv(cov, paste0(OUT, "phenotype_coverage.csv"))
write_csv(F, paste0(OUT, "experimental_metadata.csv"))
saveRDS(tree2, paste0(OUT, "experimental_tree.rds"))
