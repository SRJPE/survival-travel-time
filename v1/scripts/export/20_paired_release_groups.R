# ---- srjpe_survival: explore step 20, are release-group effects alike within a month?
#
# Question (Alex Vaisvil, 11 Dec 2026): in months with two or more mainstem
# release groups, do the survival release-group effects look alike?
#   Alike     -> most of the effect is shared by the month (river conditions),
#                so a month of wild migrants should get close to the full
#                effect in the forecast (draw_re(..., "month")).
#   Not alike -> much of it belongs to the group (release days, stock, tagging,
#                release site), so a month of wild fish averages part of it away.
#
# Second comparison: the same study in two different months. If groups in the
# same month are more alike than the same study in different months, the month
# matters more than the study (stock, protocol, release site).
#
# No refit. Uses the production telemetry fit and 02 for the group labels.
# Mainstem only: Butte and Feather never have two groups in one month.
# Reaches 1 to 3 (release-Woodson, Woodson-Butte City, Butte City-Sacramento).
# Reach 4 (Sacramento-Delta) is not identified and not used in the forecast.
#
# Shared share, per posterior draw, over a set of pairs (a, b) and reaches:
#   share = 1 - mean((a - b)^2) / (2 * mean((a^2 + b^2) / 2))
# If a = m + e1 and b = m + e2 (m shared, e's own), share = var(m) / (var(m) + var(e)).
# 1 = identical, 0 = unrelated, below 0 = more different than unrelated.
# A group with few fish has an effect that is mostly prior; its draws are
# unrelated to its partner's and pull the share toward 0. So the main sets use
# only pairs where both groups are informed by their own data (min_inform).
#
# Writes
#   results/tables/20_groups.csv            one row per mainstem release group: study, month,
#                                           origin, fish, release days
#   results/tables/20_group_effects.csv     one row per group x reach: effect, sd, how informed
#   results/tables/20_pairs.csv             one row per pair x reach: both effects, difference
#   results/tables/20_shared_share.csv      share shared, by set of pairs; intervals from the
#                                           posterior alone and with the pairs resampled
#   results/figures/20_paired_groups.png    effects of groups that share a month
#
# Run time: a few minutes, mostly loading the fit (several GB).

rm(list = ls())
library(here)
library(dplyr)
library(tidyr)
library(purrr)
library(readr)
library(ggplot2)

config <- list(
  fit_file   = here("results", "fit_CovIndCont_studymonth_ncRE_KLdelta_MaxFlow_FL.Rdata"),  # 03_fit_telemetry.R
  reaches    = 1:3,
  min_inform = 0.3,          # informed: posterior sd at least 30% below the median RE_sd for that reach
  interval   = c(0.1, 0.9)   # 80% intervals
)

dir.create(here("results", "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("results", "figures"), recursive = TRUE, showWarnings = FALSE)

okabe_ito <- c(hatchery = "#E69F00", wild = "#0072B2")

# ---- Functions ----------------------------------------------------------------

# One row per release group, from 02's fish table. Origin: hatchery if the fish
# type names Coleman (CNFH), otherwise wild. Check the table: RBDD_2018 has
# fish type "Chinook" and comes out wild.
group_summary <- function(fish) {
  fish |>
    mutate(release_day = as.Date(fish_release_date, format = "%m/%d/%Y")) |>
    summarise(study         = first(StudyID),
              year          = first(year),
              month         = first(month),
              n_fish        = n(),
              fl_mm         = round(mean(fish_length), 1),
              origin        = if_else(any(grepl("CNFH", fish_type, ignore.case = TRUE)), "hatchery", "wild"),
              fish_type     = paste(sort(unique(fish_type)), collapse = "/"),
              release_site  = paste(sort(unique(release_location)), collapse = "/"),
              release_days  = n_distinct(release_day),
              first_release = min(release_day),
              last_release  = max(release_day),
              .by = rel_group)
}

# Long draws of S_RE: draw x group x reach
effect_draws <- function(S_RE, reaches) {
  grid <- expand_grid(reach = reaches, rg = seq_len(dim(S_RE)[2]), draw = seq_len(dim(S_RE)[1]))
  mutate(grid, effect = S_RE[cbind(draw, rg, reach)])
}

# Pairs of groups: same year and month but a different study, or the same
# study in a different month
make_pairs <- function(groups) {
  cross_join(rename_with(groups, \(n) paste0(n, "_a")),
             rename_with(groups, \(n) paste0(n, "_b"))) |>
    filter(rg_a < rg_b) |>
    mutate(kind = case_when(year_a == year_b & month_a == month_b & study_a != study_b ~ "same month",
                            study_a == study_b & month_a != month_b                     ~ "same study")) |>
    filter(!is.na(kind)) |>
    mutate(origins = if_else(origin_a == origin_b, paste(origin_a, origin_b, sep = "-"), "hatchery-wild"),
           pair = row_number())
}

# resample_pairs = TRUE also resamples the pairs (one bootstrap per draw), so the
# interval carries how few pairs there are, not only posterior uncertainty
shared_share <- function(pair_draws, resample_pairs = FALSE) {
  by_pair <- summarise(pair_draws, ssd = sum((a - b)^2), ss = sum((a^2 + b^2) / 2), n = n(),
                       .by = c(draw, pair))
  if (resample_pairs) {
    by_pair <- by_pair |> group_by(draw) |> slice_sample(prop = 1, replace = TRUE) |> ungroup()
  }
  by_pair |>
    summarise(msd = sum(ssd) / sum(n), ms = sum(ss) / sum(n), .by = draw) |>
    mutate(share = 1 - msd / (2 * ms))
}

summarise_draws <- function(x, interval) {
  tibble(median = median(x), lo = quantile(x, interval[1]), hi = quantile(x, interval[2]),
         p_above_half = mean(x > 0.5))
}

# ---- Groups (02) --------------------------------------------------------------
d02 <- new.env()
source(here("scripts", "refit", "02_get_data.R"), local = d02)
groups <- tibble(rg = seq_along(d02$RelGp), rel_group = d02$RelGp) |>
  left_join(group_summary(d02$d_Sac_sort), by = "rel_group")
stopifnot(!anyNA(groups$study))
rm(d02); invisible(gc())

# ---- Release-group effects (fit) ----------------------------------------------
fit_env <- new.env()
load(config$fit_file, envir = fit_env)                      # object: fit
post <- rstan::extract(fit_env$fit, pars = c("S_RE", "RE_sd"))
rm(fit_env); invisible(gc())
stopifnot(dim(post$S_RE)[2] == nrow(groups), dim(post$S_RE)[3] >= max(config$reaches))

# ---- Effects by group and reach -----------------------------------------------
re_sd_median <- apply(post$RE_sd, 2, median)
draws <- effect_draws(post$S_RE, config$reaches)

group_effects <- draws |>
  summarise(mean = mean(effect), sd = sd(effect),
            lo = quantile(effect, config$interval[1]), hi = quantile(effect, config$interval[2]),
            .by = c(rg, reach)) |>
  mutate(re_sd    = re_sd_median[reach],
         inform   = 1 - sd / re_sd,               # 0 = all prior, 1 = pinned down by the data
         informed = inform >= config$min_inform) |>
  left_join(select(groups, rg, study, year, month, origin, n_fish, release_days), by = "rg") |>
  arrange(year, month, study, reach)

# ---- Pairs ----------------------------------------------------------------------
pairs <- make_pairs(groups)
informed_flags <- select(group_effects, rg, reach, informed)

pair_draws <- pairs |>
  select(pair, kind, origins, rg_a, rg_b) |>
  inner_join(rename(draws, rg_a = rg, a = effect), by = "rg_a", relationship = "many-to-many") |>
  inner_join(rename(draws, rg_b = rg, b = effect), by = c("rg_b", "reach", "draw")) |>
  left_join(rename(informed_flags, rg_a = rg, informed_a = informed), by = c("rg_a", "reach")) |>
  left_join(rename(informed_flags, rg_b = rg, informed_b = informed), by = c("rg_b", "reach")) |>
  mutate(informed_both = informed_a & informed_b)

pair_table <- pair_draws |>
  summarise(mean_a = mean(a), mean_b = mean(b),
            diff = mean(a - b),
            diff_lo = quantile(a - b, config$interval[1]), diff_hi = quantile(a - b, config$interval[2]),
            p_same_sign = mean(sign(a) == sign(b)),
            informed_both = first(informed_both),
            .by = c(pair, kind, origins, reach)) |>
  left_join(select(pairs, pair, study_a, study_b, year_a, month_a, month_b, n_fish_a, n_fish_b), by = "pair") |>
  arrange(kind, year_a, month_a, pair, reach)

# ---- Shared share ---------------------------------------------------------------
sets <- list(
  "same month, both informed"                = \(p) filter(p, kind == "same month", informed_both),
  "same month, hatchery-wild, both informed" = \(p) filter(p, kind == "same month", origins == "hatchery-wild", informed_both),
  "same month, all pairs"                    = \(p) filter(p, kind == "same month"),
  "same study, both informed"                = \(p) filter(p, kind == "same study", informed_both)
)

set.seed(20261211)
uncertainty <- c("posterior" = FALSE, "posterior and pairs" = TRUE)
share_draws <- imap(sets, \(pick, set) {
  chosen <- pick(pair_draws)
  if (!nrow(chosen)) return(NULL)
  imap(uncertainty, \(resample, label) mutate(shared_share(chosen, resample), uncertainty = label)) |>
    list_rbind() |>
    mutate(set = set, n_pairs = n_distinct(chosen$pair),
           n_pair_reaches = nrow(distinct(chosen, pair, reach)))
}) |>
  list_rbind()

share_table <- share_draws |>
  summarise(summarise_draws(share, config$interval), .by = c(set, uncertainty, n_pairs, n_pair_reaches))

# Month minus study, draw by draw: above 0 means groups in the same month are
# more alike than the same study across months
month_minus_study <- share_draws |>
  filter(set %in% c("same month, both informed", "same study, both informed")) |>
  select(draw, uncertainty, set, share) |>
  pivot_wider(names_from = set, values_from = share)
if (ncol(month_minus_study) == 4) {
  month_row <- month_minus_study |>
    mutate(diff = `same month, both informed` - `same study, both informed`) |>
    summarise(median = median(diff),
              lo = quantile(diff, config$interval[1]), hi = quantile(diff, config$interval[2]),
              p_above_zero = mean(diff > 0), .by = uncertainty) |>
    mutate(set = "same month minus same study (both informed)")
  share_table <- bind_rows(share_table, month_row)
}

# ---- Write ----------------------------------------------------------------------
write_csv(select(groups, -rg), here("results", "tables", "20_groups.csv"))
write_csv(group_effects, here("results", "tables", "20_group_effects.csv"))
write_csv(pair_table, here("results", "tables", "20_pairs.csv"))
write_csv(share_table, here("results", "tables", "20_shared_share.csv"))

# ---- Figure: groups that share a month -------------------------------------------
shared_months <- groups |> add_count(year, month, name = "n_groups") |> filter(n_groups > 1)
fig_data <- group_effects |>
  semi_join(shared_months, by = "rg") |>
  mutate(month_label = paste(year, month.abb[month]),
         month_label = factor(month_label, unique(month_label[order(year, month)])),
         group_label = paste0(study, " (", n_fish, ")"),
         informed = if_else(informed, "informed", "mostly prior"))

fig <- ggplot(fig_data, aes(factor(reach), mean, colour = origin, group = group_label)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_pointrange(aes(ymin = lo, ymax = hi, shape = informed),
                  position = position_dodge(width = 0.6), fill = "white") +
  facet_wrap(~ month_label, ncol = 5) +
  scale_colour_manual(values = okabe_ito) +
  scale_shape_manual(values = c(informed = 16, `mostly prior` = 21)) +
  labs(x = "Reach (1 release-Woodson, 2 Woodson-Butte City, 3 Butte City-Sacramento)",
       y = "Survival release-group effect (logit), mean and 80% interval",
       colour = NULL, shape = NULL,
       caption = "Mainstem months with two or more release groups. Open symbols: groups whose effect is mostly prior.") +
  theme_bw() +
  theme(legend.position = "bottom")
ggsave(here("results", "figures", "20_paired_groups.png"), fig, width = 11, height = 6, dpi = 200)

# ---- Console summary ---------------------------------------------------------------
cat("\nGroups sharing a month:\n")
print(select(shared_months, year, month, study, origin, n_fish, release_days), n = Inf)
cat("\nRelease days per group (all mainstem groups):\n")
print(table(groups$release_days))
cat("\nShared share (80% interval):\n")
print(share_table, width = Inf)
