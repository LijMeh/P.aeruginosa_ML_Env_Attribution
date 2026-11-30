# ============================================================================
# Helpers shared by the figure scripts
# ============================================================================

# Environment names as they appear in the genome metadata (left) and the names
# used in the figures (right). Labels without a figure name are dropped.
niche_map <- c(
  "Bronchiectasis"       = "Bronchiectasis",
  "CF"                   = "Adult CF",
  "early.CF"             = "Pediatric CF",
  "Early CF"             = "Pediatric CF",
  "Early.CF"             = "Pediatric CF",
  "Urinary"              = "Urinary",
  "Gastrointestinal"     = "Gastrointestinal",
  "Wound"                = "Wound",
  "Blood"                = "Blood",
  "Aquatic"              = "Aquatic",
  "Ocean"                = "Aquatic",
  "Hospital Environment" = "Hospital",
  "Hospital.Environment" = "Hospital",
  "Rectal/Feces"         = "Fecal",
  "Rectal-Feces"         = "Fecal",
  "Rectal.Feces"         = "Fecal",
  "Adult CF"             = "Adult CF",
  "Pediatric CF"         = "Pediatric CF",
  "Hospital"             = "Hospital",
  "Fecal"                = "Fecal"
)

# Rename a vector of environment names; unknown names become NA
remap_niches <- function(niche_vector) {
  dplyr::recode(niche_vector, !!!niche_map, .default = NA_character_)
}

# Rename environment names inside quoted label strings such as "['CF', 'Wound']"
remap_labels <- function(label_string, map = niche_map) {
  result <- label_string
  for (old_name in names(map)) {
    result <- gsub(paste0("'", old_name, "'"), paste0("'", map[[old_name]], "'"),
                   result, fixed = TRUE)
  }
  result
}

# The two clades analysed in the study
clades <- c("A", "B")
