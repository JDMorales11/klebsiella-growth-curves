# 02_eda.R: exploratory analysis and quality control
# Input : data/processed/absorbance_long.csv
# Output: figures/fig01-fig05 (PNG) and console summaries

library(tidyverse)
library(here)

dir.create(here("figures"), showWarnings = FALSE, recursive = TRUE)

# ---- Load and label ----------------------------------------------------------
tidy <- read_csv(here("data", "processed", "absorbance_long.csv"),
                 show_col_types = FALSE) |>
  mutate(
    temp_lab  = factor(temp_c, levels = c(22, 37, 47),
                       labels = c("Room temp. (22 °C)", "37 °C", "47 °C")),
    ph_f      = factor(ph, levels = c(6, 7), labels = c("pH 6.0", "pH 7.0")),
    replicate = factor(replicate)
  )

theme_set(theme_minimal(base_size = 12) + theme(legend.position = "bottom"))
pal_ph  <- c("pH 6.0" = "#D55E00", "pH 7.0" = "#0072B2")
lty_rep <- c("1" = "solid", "2" = "dashed")

save_fig <- function(p, name, w = 9, h = 4.5) {
  ggsave(here("figures", name), p, width = w, height = h, dpi = 300, bg = "white")
}

curve_plot <- function(data, y, ylab, title) {
  ggplot(data, aes(time_min, {{ y }}, colour = ph_f,
                   linetype = replicate, group = group)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.8) +
    facet_wrap(~ temp_lab) +
    scale_colour_manual(values = pal_ph, name = NULL) +
    scale_linetype_manual(values = lty_rep, name = "Replicate") +
    scale_x_continuous(breaks = seq(0, 150, 30)) +
    labs(x = "Time (min)", y = ylab, title = title)
}

# ---- Fig 1-2: growth curves (linear and semilog) ---------------------------------
p1 <- curve_plot(tidy, od600, "OD600", "Growth curves (linear scale)")
save_fig(p1, "fig01_od_vs_time.png")

p2 <- curve_plot(tidy, od600, "OD600 (log scale)", "Growth curves (semilog)") +
  scale_y_log10(breaks = c(0.03, 0.05, 0.1, 0.2, 0.4))
save_fig(p2, "fig02_od_semilog.png")

# ---- Fig 3: agreement between replicates at 37 C -----------------------------
rep37 <- tidy |>
  filter(temperature == "37") |>
  select(ph_f, time_min, replicate, od600, ln_od) |>
  pivot_wider(names_from = replicate, values_from = c(od600, ln_od),
              names_sep = "_rep") |>
  mutate(diff_od = od600_rep1 - od600_rep2,
         diff_ln = ln_od_rep1 - ln_od_rep2)

cat("\n== Replicate agreement at 37 C (rep1 = groups 2 and 5; rep2 = groups 7 and 8) ==\n")
rep37 |>
  select(ph_f, time_min, od600_rep1, od600_rep2, diff_od, diff_ln) |>
  mutate(across(where(is.numeric), ~ round(.x, 3))) |>
  print(n = Inf)

# Within-pair SD of ln(OD): sqrt(mean(d^2) / 2), using t >= 60 min
noise <- rep37 |>
  filter(time_min >= 60) |>
  summarise(n_pairs = n(), s_within_ln = sqrt(mean(diff_ln^2) / 2))
cat("\nWithin-pair SD of ln(OD), t >= 60 min:\n")
print(noise)

p3 <- ggplot(rep37, aes(od600_rep1, od600_rep2,
                        colour = ph_f, shape = factor(time_min))) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted") +
  geom_point(size = 2.4) +
  coord_equal() +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal_ph, name = NULL) +
  scale_shape_discrete(name = "Time (min)") +
  labs(x = "OD600, replicate 1", y = "OD600, replicate 2",
       title = "Replicate agreement at 37 °C (dotted line = 1:1)")
save_fig(p3, "fig03_replicates_37C.png", w = 6.5, h = 6)

# ---- Late change 120 -> 150 min (group 6 'decline') -------------------------------
late_change <- tidy |>
  filter(time_min %in% c(120, 150)) |>
  select(group, condition, time_min, ln_od) |>
  pivot_wider(names_from = time_min, values_from = ln_od, names_prefix = "t") |>
  mutate(dln_120_150 = t150 - t120) |>
  arrange(dln_120_150)

cat("\n== Change in ln(OD) from 120 to 150 min, by group ==\n")
late_change |>
  mutate(across(where(is.numeric), ~ round(.x, 3))) |>
  print(n = Inf)

g6          <- filter(late_change, group == 6)$dln_120_150
noise_scale <- noise$s_within_ln * sqrt(2)  # rough SD of a difference of two readings
cat(sprintf(
  "\nGroup 6 ln-change: %.3f | rough noise scale of a difference: %.3f (not a formal test)\n",
  g6, noise_scale))

# ---- Fig 4: interval growth rates --------------------------------------------------
rates <- tidy |>
  group_by(group) |>
  arrange(time_min, .by_group = TRUE) |>
  mutate(
    rate_h = (ln_od - dplyr::lag(ln_od)) / ((time_min - dplyr::lag(time_min)) / 60),
    t_mid  = (time_min + dplyr::lag(time_min)) / 2
  ) |>
  ungroup() |>
  filter(!is.na(rate_h))

p4 <- ggplot(rates, aes(t_mid, rate_h, colour = ph_f,
                        linetype = replicate, group = group)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.8) +
  facet_wrap(~ temp_lab) +
  scale_colour_manual(values = pal_ph, name = NULL) +
  scale_linetype_manual(values = lty_rep, name = "Replicate") +
  scale_x_continuous(breaks = seq(15, 135, 30)) +
  labs(x = "Interval midpoint (min)", y = "Interval growth rate (1/h)",
       title = "Interval growth rate = change in ln(OD) per hour")
save_fig(p4, "fig04_interval_rates.png")

# ---- Fig 5: initial OD (T0) by group -------------------------------------------------
t0 <- filter(tidy, time_min == 0)
cat(sprintf("\nT0 OD600 range: %.3f to %.3f\n", min(t0$od600), max(t0$od600)))

p5 <- ggplot(t0, aes(od600, reorder(condition, od600), colour = ph_f)) +
  geom_point(size = 3) +
  scale_colour_manual(values = pal_ph, name = NULL) +
  labs(x = "OD600 at T0", y = NULL,
       title = "Initial OD by group (T0 read up to ~10 min after inoculation)")
save_fig(p5, "fig05_t0_by_group.png", w = 7.5, h = 4)

cat("\nDone. Figures saved in figures/\n")
