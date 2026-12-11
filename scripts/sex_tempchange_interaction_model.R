library(dplyr)
library(lubridate)
library(glmmTMB)

# Classify each individual by its consistent sex across ALL captures
# consistent male   = ever M, never F  (allows M/U/U... )
# consistent female = ever F, never M  (allows F/U/U... )
# dropped           = U-only, or ever both M and F
sex_lookup <- dat30comb2 %>%
  group_by(Individual_ID2) %>%
  summarize(
    ever_male   = any(Sex == "M"),
    ever_female = any(Sex == "F")
  ) %>%
  mutate(
    Sex_consistent = case_when(
      ever_male & !ever_female ~ "M",
      ever_female & !ever_male ~ "F",
      TRUE                     ~ NA_character_
    )
  ) %>%
  filter(!is.na(Sex_consistent)) %>%
  select(Individual_ID2, Sex_consistent)

# Keep only consistently-sexed individuals, attach the individual-level label
dat30sexed <- dat30comb2 %>%
  filter(Individual_ID2 %in% sex_lookup$Individual_ID2) %>%
  left_join(sex_lookup, by = "Individual_ID2") %>%
  mutate(Date = mdy(Date))

# Same interval pipeline as before, carrying Sex_consistent through
#creates data RECAPS_SEXED, WHICH ONLY INCLUDES RECAPS WITH UNAMBIGIOUS SEX DETERMINATION

sexed_sorted <- dat30sexed %>%
  arrange(Site, Individual_ID2, Date)

recapture_intervals_sexed <- sexed_sorted %>%
  group_by(Site, Individual_ID2) %>%
  filter(n() > 1) %>%
  mutate(
    days_elapsed  = as.numeric(Date - lag(Date)),
    temp_change   = meantemp - lag(meantemp),
    BC_change     = BC - lag(BC),
    previous_date = lag(Date),
    current_date  = Date,
    previous_BC   = lag(BC),
    current_BC    = BC,
    previous_temp = lag(meantemp),
    current_temp  = meantemp
  ) %>%
  filter(!is.na(days_elapsed)) %>%
  ungroup() %>%
  select(
    Site, Individual_ID2, Sex_consistent,
    previous_date, current_date, days_elapsed,
    previous_temp, current_temp, temp_change,
    previous_BC, current_BC, BC_change
  )

recaps2_sexed <- subset(recapture_intervals_sexed, days_elapsed > 0 & days_elapsed < 400)


#switch the reference group to look at whether the relationship holds for just males
recaps2_sexed$Sex_consistent <- relevel(factor(recaps2_sexed$Sex_consistent), ref = "M")

glmmSEX_M <- glmmTMB(
  BC_change ~ temp_change * Sex_consistent +
    (1 | Individual_ID2) + (1 | current_date),
  family = gaussian, data = recaps2_sexed
)
summary(glmmSEX_M)
confint(glmmSEX_M)

#count unique salamanders
cat("Number of unique marks in IndividualID:", length(unique(recaps2_sexed$Individual_ID2)), "\n")
