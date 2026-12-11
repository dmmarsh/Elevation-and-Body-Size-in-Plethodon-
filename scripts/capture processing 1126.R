library(ggplot2)
library(dplyr)
library(glmmTMB)
library(lubridate)

#analysis of changes in temperature and changes in body condition for P. cinereus
#in cover board arrays at Belle Isle, Richmond VA

#script uses data "dat30comb2.csv"


#factor coding for relevant categorical variables
dat30comb2$Individual_ID2<-as.factor(dat30comb2$Individual_ID2)
dat30comb2$Date<-as.factor(dat30comb2$Date)
dat30comb2$Site<-as.factor(dat30comb2$Site)
dat30comb2$Sex<-as.factor(dat30comb2$Sex)
dat30comb2$Morph<-as.factor(dat30comb2$Morph)

#summarize body condition, temp, and soil moisture by site
dat30summary<-dat30comb2 %>%
  group_by(Date) %>%
  summarize(meanBC=mean(BC), meantemp=mean(meantemp),
            meanSM=mean(mean_ms))

#relationship of mean body condition and temperature by survey date
ggplot(dat30summary, aes(x=meantemp, y=meanBC))+
  geom_point(size=2)+
  geom_smooth(method="lm")

lmTEMP<-lm(meanBC ~ meantemp, data=dat30summary)
summary(lmTEMP)
confint(lmTEMP)

#relationship between mean BC and soil moisture by survey date
ggplot(dat30summary, aes(x=meanSM, y=meanBC))+
  geom_point(size=2)+
  geom_smooth(method="lm")


lmSM<-lm(meanBC ~ meanSM, data=dat30summary)
summary(lmSM)
confint(lmSM)

#OK NOW TO EXTRACT CHANGES BETWEEN CAPTURE DATES

# Process salamander recapture data to calculate changes between captures


# Sort the data by Site, MarkFinal, and Date
salamander_sorted <- dat30comb2 %>%
  mutate(Date = mdy(Date)) %>%  # Convert date string to Date object
  arrange(Site, Individual_ID2, Date)

# Calculate changes between successive captures
recapture_intervals <- salamander_sorted %>%
  group_by(Site, Individual_ID2) %>%
  filter(n() > 1) %>%  # Keep only individuals captured more than once
  mutate(
    days_elapsed = as.numeric(Date - lag(Date)),
    temp_change = meantemp - lag(meantemp),
    BC_change = BC - lag(BC),
    previous_date = lag(Date),
    current_date = Date,
    previous_BC = lag(BC),
    current_BC = BC,
    previous_temp = lag(meantemp),
    current_temp = meantemp
  ) %>%
  filter(!is.na(days_elapsed)) %>%  # Remove first capture (no prior capture to compare)
  ungroup() %>%
  select(
    Site,
    Individual_ID2,
    previous_date,
    current_date,
    days_elapsed,
    previous_temp,
    current_temp,
    temp_change,
    previous_BC,
    current_BC,
    BC_change
  )

# View the results
head(recapture_intervals)

# Summary statistics
summary(recapture_intervals)

# Optional: Save to CSV
# write.csv(recapture_intervals, "salamander_recapture_intervals.csv", row.names = FALSE)

# Optional: Visualize relationship between temp change and BC change

ggplot(recapture_intervals, aes(x = temp_change, y = BC_change)) +
  geom_point(alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE) +
  labs(
    title = "Body Condition Change vs Temperature Change",
    x = "Change in Mean Temperature (°C)",
    y = "Change in Body Condition",
    color = "Site"
  ) +
  theme_minimal()


recaps2<-subset(recapture_intervals, days_elapsed>0 & days_elapsed<400)
recaps2$Individual_ID2<-paste(recaps2$Site, recaps2$Individual_ID2)
recaps2$Individual_ID2<-as.factor(recaps2$Individual_ID2)
recaps2$current_date<-as.factor(recaps2$current_date)
summary(recaps2)
unique(recaps2$Individual_ID2)  #just counting number of salamanders here

#view caps/recaps by month
recaps2$current_date <- as.Date(recaps2$current_date)              # parse YYYY-MM-DD
recaps2$month <- factor(months(recaps2$current_date, abbreviate = TRUE),
                   levels = month.abb)    # ordered Jan...Dec

ggplot(recaps2, aes(x = month)) +
  geom_bar() +
  scale_x_discrete(drop = FALSE) +       # keep empty months visible
  labs(x = "Month", y = "Frequency")

#make subsets for different time intervals
recaps2_short<-subset(recaps2, days_elapsed<32)
recaps2_long<-subset(recaps2, days_elapsed>300 & days_elapsed<400)
recaps2_med<-subset(recaps2, days_elapsed>90 & days_elapsed<270)

#overall analysis of temperature change vs. body condition change between dates
library(glmmTMB)
glmmCHANGE<-glmmTMB(BC_change ~ temp_change+ (1|Individual_ID2) + (1|current_date), family=gaussian, data=recaps2)
summary(glmmCHANGE)
confint(glmmCHANGE)

#SHORT TERM RECAPTURES
ggplot(recaps2_short, aes(x = temp_change, y = BC_change)) +
  geom_point(size=2) +
  geom_smooth(method = "lm") +
  labs(
    title = "Short term recaps, <31 days",
    x = "Change in Soil Temperature",
    y = "Change in Body Condition") +
  theme_minimal()


glmmSHORT<-glmmTMB(BC_change ~ temp_change+ (1|Individual_ID2) + (1|current_date), family=gaussian, data=recaps2_short)
summary(glmmSHORT)
confint(glmmSHORT)

#MEDIUM TERM RECAPTURES
ggplot(recaps2_med, aes(x = temp_change, y = BC_change)) +
  geom_point(size=2) +
  geom_smooth(method = "lm") +
  labs(
    title = "Medium term recaps, 90-270 days",
    x = "Change in Soil Temperature",
    y = "Change in Body Condition") +
  theme_minimal()


glmmMED<-glmmTMB(BC_change ~ temp_change+ (1|Individual_ID2) + (1|current_date), family=gaussian, data=recaps2_med)
summary(glmmMED)
confint(glmmMED)



#long-term recaps (i.e. year to year)
ggplot(recaps2_long, aes(x = temp_change, y = BC_change)) +
  geom_point(size=2) +
  geom_smooth(method = "lm") +
  labs(
    title = "Long-term recaps, 300-400 days",
    x = "Change in Soil Temperature",
    y = "Change in Body Condition") +
  theme_minimal()

glmmLONG<-glmmTMB(BC_change ~ temp_change+ (1|Individual_ID2), family=gaussian, data=recaps2_long)
summary(glmmLONG)
confint(glmmLONG)



#this analysis looks at individuals over multiple recapture intervals just to get proportion of variation associated
#with individual and temperature

# Count how many unique individuals there are

cat("Number of unique marks in IndividualID:", length(unique(dat30comb2$Individual_ID2)), "\n")

# Look at individuals captured multiple times
recap_counts <- dat30comb2 %>%
  group_by(Individual_ID2) %>%
  summarize(n_captures = n()) %>%
  arrange(desc(n_captures))

cat("\nIndividuals with most captures:\n")
print(head(recap_counts, 10))

# Plot distribution of capture frequencies
library(ggplot2)
ggplot(recap_counts, aes(x = n_captures)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black") +
  labs(title = "Distribution of Capture Frequencies",
       x = "Number of Captures per Individual",
       y = "Count") +
  theme_minimal()

library(glmmTMB)
sal_effect<-glmmTMB(BC ~ meantemp + (1|Individual_ID2), family=gaussian, data=dat30comb2)
summary(sal_effect)

library(performance)
# Get R² values
r2_values <- r2_nakagawa(sal_effect)  # Replace with your actual model object
print(r2_values)

# Calculate individual contribution
individual_contribution <- r2_values$R2_conditional - r2_values$R2_marginal

cat("\nVariance explained by:\n")
cat("Temperature (marginal R²):", round(r2_values$R2_marginal * 100, 1), "%\n")
cat("Individuals (difference):", round(individual_contribution * 100, 1), "%\n")
cat("Total (conditional R²):", round(r2_values$R2_conditional * 100, 1), "%\n")


