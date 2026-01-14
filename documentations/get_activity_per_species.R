
activity_patterns_withRefs_small <- readRDS("documentations/activity_patterns_withRefs_small.rds")

activity_pat_new <- activity_patterns_withRefs_small %>%
  left_join(unique(activity_patterns %>% select(id, species)), by = "id")
activity_pat_new <- activity_pat_new %>%
  mutate(
    species = case_when(
      species == "Anopheles gambiae ss" ~ "gambiae_ss",
      species == "Anopheles arabiensis" ~ "arabiensis",
      TRUE ~ species
    )
  ) %>%

  mutate(
    complex = case_when(
      species %in% c("Anopheles gambiae sl",
                     "arabiensis",
                     "gambiae_ss",
                     "Anopheles melas",
                     "Anopheles merus",
                     "Anopheles gambiae") ~ "gambiae",

      species %in% c("Anopheles funestus",
                     "Anopheles aconitus",
                     "Anopheles culicifacies A",
                     "Anopheles culicifacies B",
                     "Anopheles culicifacies C",
                     "Anopheles culicifacies D",
                     "Anopheles culicifacies E",
                     "Anopheles flavirostris",
                     "Anopheles fluviatilis",
                     "Anopheles fluviatilis S",
                     "Anopheles fluviatilis T",
                     "Anopheles harrisoni",
                     "Anopheles minimus") ~ "funestus",

      TRUE ~ NA_character_
    )
  ) %>%

  filter(
    !(sampling %in% c("HBI", "HBO") & !(complex %in% c("gambiae", "funestus")))
  )


heures_ordonnees <- c(
  sprintf("%02d.00_%02d.00", 16:23, 17:24),
  sprintf("%02d.00_%02d.00", 0:6, 1:7),
  "07.00_08.00"
)
heures_ordonnees <- gsub("24.00", "00.00", heures_ordonnees)

activity_pat_new <- activity_pat_new %>%
  mutate(hour = factor(hour, levels = heures_ordonnees, ordered = TRUE)) %>%
  complete(id, hour = heures_ordonnees, fill = list(value = 0))




split_complex_mean <- function(my_activity_patterns) {
  heures_ordonnees <- c(
    sprintf("%02d.00_%02d.00", 16:23, 17:24),
    sprintf("%02d.00_%02d.00", 0:6, 1:7),
    "07.00_08.00"
  )
  heures_ordonnees <- gsub("24.00", "00.00", heures_ordonnees)

  process_complex <- function(complex_type) {
    # Vérifie si le complex est présent dans la colonne "complex"
    if (complex_type %in% unique(my_activity_patterns$complex)) {
      df <- my_activity_patterns %>% filter(complex == complex_type)
    } else {
      # Sinon, on cherche dans la colonne "species"
      df <- my_activity_patterns %>% filter(species == complex_type)
    }

    # HBI
    HBI <- df %>%
      filter(sampling == "HBI") %>%
      group_by(hour) %>%
      summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
      pull(value)

    # HBO
    HBO <- df %>%
      filter(sampling == "HBO") %>%
      group_by(hour) %>%
      summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
      pull(value)

    # humans indoors
    IND <- my_activity_patterns %>%
      filter(sampling == "IND") %>%
      group_by(hour) %>%
      summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
      pull(value)

    # humans in bed
    BED <- my_activity_patterns %>%
      filter(sampling == "BED") %>%
      group_by(hour) %>%
      summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
      pull(value)

    list(HBI = HBI, HBO = HBO, humans_indoors = IND, humans_in_bed = BED)
  }

  list(
    gambiae = process_complex("gambiae"),
    funestus = process_complex("funestus"),
    gambiae_ss = process_complex("gambiae_ss"),
    arabiensis = process_complex("arabiensis")

  )
}


