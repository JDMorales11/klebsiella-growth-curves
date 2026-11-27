# 01_tidy.R: raw wide table -> tidy long format
# Input : data/raw/absorbance_wide.csv   (one row per flask)
# Output: data/processed/absorbance_long.csv (one row per flask x time point)

library(tidyverse)
library(here)

ROOM_TEMP_C <- 22  # laboratory temperature during the room-temperature runs

raw <- read_csv(
  here("data", "raw", "absorbance_wide.csv"),
  col_types = cols(group = "i", temperature = "c", ph = "d", .default = "d")
)

tidy <- raw |>
  pivot_longer(
    starts_with("min_"),
    names_prefix    = "min_",
    names_to        = "time_min",
    names_transform = as.integer,
    values_to       = "od600"
  ) |>
  mutate(
    temperature = factor(temperature, levels = c("ambient", "37", "47")),
    temp_c      = if_else(temperature == "ambient", ROOM_TEMP_C,
                          as.numeric(as.character(temperature)))
  ) |>
  # Replicates share temperature and pH (groups 2/7 and 5/8 at 37 C)
  group_by(temperature, ph) |>
  mutate(replicate = dense_rank(group)) |>
  ungroup() |>
  mutate(
    condition = paste0(
      "G", group, " - ",
      if_else(temperature == "ambient", "Tamb", paste0("T", temperature)),
      ", pH ", sprintf("%.1f", ph),
      if_else(replicate > 1, " (rep)", "")
    ),
    ln_od = log(od600)
  ) |>
  select(group, condition, temperature, temp_c, ph, replicate,
         time_min, od600, ln_od) |>
  arrange(group, time_min)

# Sanity checks
stopifnot(
  nrow(tidy) == 48,
  !anyNA(tidy$od600),
  all(tidy$od600 > 0),
  setequal(unique(tidy$time_min), c(0L, 30L, 60L, 90L, 120L, 150L)),
  all(count(tidy, group)$n == 6),
  max(tidy$replicate) == 2
)

dir.create(here("data", "processed"), showWarnings = FALSE, recursive = TRUE)
write_csv(tidy, here("data", "processed", "absorbance_long.csv"))

print(count(tidy, temperature, temp_c, ph, replicate, name = "n_points"))
