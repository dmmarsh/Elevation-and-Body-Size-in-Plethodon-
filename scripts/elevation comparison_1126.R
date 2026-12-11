dat<-elevation_transect_data_524_corrected
library(dplyr)
library(ggplot2)
library(glmmTMB)


#factor codings for categorical variables
dat$SITE<-as.factor(dat$SITE)
dat$SITE_ID<-as.factor(dat$SITE_ID)
dat$SURVEY_ID<-as.factor(dat$SURVEY_ID)
dat$DATE<-as.factor(dat$DATE)
dat$SAL_ID<-as.factor(dat$SAL_ID)
dat$SPECIES<-as.factor(dat$SPECIES)
dat$ENTERED_BY<-as.factor(dat$ENTERED_BY)
dat$ELEV<-as.factor(dat$ELEV)
dat$PASS<-as.factor(dat$PASS)
dat$PAIR<-as.factor(dat$PAIR)
summary(dat)

#just counting them here for sample size
library(dplyr)

counts<- dat %>%
  group_by(SPECIES) %>%
  summarise(
    n_unique    = n_distinct(SAL_ID),
    n_over_30  = n_distinct(SAL_ID[SVL > 30 & !is.na(SVL)])
  )

#THIS IS FOR VISUALIZING SVL AND MASS. ALSO USED IN TAIL LOSS/HATCLING ANALYSES. 
#average body condition within salamanders
salmeans<- dat %>%
  group_by(DATE, SAL_ID, SITE_ID, SURVEY_ID, SPECIES, SITE, ELEV, PASS, PAIR) %>%
  summarize(meanSVL = mean(SVL, na.rm = TRUE), meanTL = mean(TL, na.rm = TRUE),
            meanMASS = mean(MASS, na.rm = TRUE), tail=first(TAILLOSS), hatchling=first(hatchling),
            eggsPA = first(EGGS))

summary(salmeans)

#filter out mass values for salamanders of less than 30 SVL (some were weighed but these are not considered reliable)
salmeans <- salmeans %>%
  mutate(meanMASS = if_else(meanSVL >= 30, meanMASS, NA_real_))

#this is the subset with SVL > 30
adult_means<-subset(salmeans, meanSVL>30)  

#THESE SUBSETS INCLUDE MULTIPLE MEASUREMENTS FOR EACH SALAMANDER (WITH SAL_ID RANDOM EFFECT)
adult_sals<-subset(dat, SVL>30)
adult_RBS<-subset(adult_sals, SPECIES=="RB")
adult_BLS<-subset(adult_sals, SPECIES=="BL")
all_RBS<-subset(dat, SPECIES=="RB")
all_BLS<-subset(dat, SPECIES=="BL")

#body condition for redbacks
lmRB<-lm(log(MASS)~log(SVL) + log(TL), data=adult_RBS, na.action=na.exclude)
adult_RBS$BC<-residuals(lmRB)  #body condition as residuals of regression
hist(adult_RBS$BC, xlab = "Body condition", main = "Redbacks")

#body condition for Big Levels
lmBL<-lm(log(MASS)~log(SVL) + log(TL), data=adult_BLS, na.action=na.exclude)
adult_BLS$BC<-residuals(lmBL)  #body condition as residuals of regression
hist(adult_BLS$BC, xlab = "Body condition", main = "Big Levels")

all_sals_w_hatch<-rbind(all_RBS, all_BLS)
adult_all<-rbind(adult_RBS, adult_BLS)

#FINALLY, DO BODY CONDITION FOR SALMEANS (USED TO THEN GET SURVEY MEANS LATER ON)
rbmeans<-subset(salmeans, SPECIES=="RB")
blmeans<-subset(salmeans, SPECIES=="BL")

#THESE ARE BODY CONDITION MEANS JUST USED IN VISUALIZATION
lmRB<-lm(log(meanMASS)~log(meanSVL) + log(meanTL), data=rbmeans, na.action=na.exclude)
rbmeans$BC<-residuals(lmRB)  #body condition as residuals of regression
hist(rbmeans$BC, xlab = "body condition", main = "Redbacks")

#THIS IS FIGURE 2B
ggplot(rbmeans, aes(x=log(meanSVL), y=log(meanMASS)))+
  geom_point(size=2)+
  geom_smooth(method ="lm")+
  labs(x="log SVL (mm)", y="log Mass (g)")+
  coord_cartesian(xlim = c(3.4, 4.0))

  
#body condition for Big Levels (WITH MEANS, FOR VISUALIZATION)
lmBL<-lm(log(meanMASS)~ log(meanSVL) + log(meanTL), data=blmeans, na.action=na.exclude)
blmeans$BC<-residuals(lmBL)  #body condition as residuals of regression
hist(blmeans$BC, xlab = "body condition", main = "Big Levels")

#THIS IS FIGURE 2A
ggplot(blmeans, aes(x=log(meanSVL), y=log(meanMASS)))+
  geom_point(size=2)+
  geom_smooth(method ="lm")+
  labs(x="log SVL (mm)", y="log Mass (g)")+
  coord_cartesian(xlim = c(3.4, 4.0))

allmeans<-rbind(rbmeans, blmeans)
summary(allmeans)

#aggregate data by surveys to see replicates within a site

#BIG LEVELS
surveymeanBL<- blmeans %>%
  group_by(SITE_ID, ELEV, SURVEY_ID, DATE) %>%
  summarize(count=n_distinct(SAL_ID), meanBC = mean(BC, na.rm = TRUE), meanSVL2 = mean(meanSVL, na.rm = TRUE),
            propTL = mean(tail), propHatch=mean(hatchling))

#REDBACKS
surveymeanRB<- rbmeans %>%
  group_by(SITE_ID, ELEV, SURVEY_ID, DATE) %>%
  summarize(count=n_distinct(SAL_ID), meanBC = mean(BC, na.rm = TRUE), meanSVL2 = mean(meanSVL, na.rm = TRUE),
            propTL = mean(tail), propHatch=mean(hatchling))

#combine data with a species category
surveymeanBL <- surveymeanBL %>% mutate(SPECIES = "BL")
surveymeanRB <- surveymeanRB %>% mutate(SPECIES = "RB")

surveymeanALL<-bind_rows(surveymeanBL, surveymeanRB)

#checking if count related to body condition or SVL
countBC<-glmmTMB(count ~ meanBC + (1|SITE_ID), data=surveymeanALL, family=nbinom2)
summary(countBC)
confint(countBC)

countSVL<-glmmTMB(count ~ meanSVL2 + (1|SITE_ID), data=surveymeanALL, family=nbinom2)
summary(countSVL)
confint(countSVL)


#PRIMARY COMPARISONS WITH ELEVATION AND SPECIES
adult_all$SPECIES<-relevel(adult_all$SPECIES, ref="RB")

BC_INT<-glmmTMB(BC ~ ELEV + SPECIES + ELEV:SPECIES + (1|PASS/PAIR/SURVEY_ID/SAL_ID), 
                family=gaussian, data=adult_all)
summary(BC_INT)
confint(BC_INT)

BC_MAIN<-glmmTMB(BC ~ ELEV + SPECIES + (1|PASS/PAIR/SURVEY_ID/SAL_ID), 
                 family=gaussian, data=adult_all)
summary(BC_MAIN)
confint(BC_MAIN)

library(emmeans)
emmeans(BC_INT, pairwise ~ ELEV | SPECIES)   # high–low contrast within each species
emmeans(BC_INT, pairwise ~ ELEV)             # pooled contrast, averaged over species

#PRIMARY ANALYSIS FOR SVL
adult_all$SVL2<-scale(adult_all$SVL)
SVL_INT<-glmmTMB(SVL2 ~ ELEV + SPECIES + ELEV:SPECIES + (1|PAIR/SURVEY_ID/SAL_ID), 
                family=gaussian, data=adult_all)
summary(SVL_INT)
confint(SVL_INT)

#WITHOUT THE INTERACTION
SVL_MAIN<-glmmTMB(SVL2 ~ ELEV + SPECIES + (1|PAIR/SURVEY_ID/SAL_ID), 
                 family=gaussian, data=adult_all)
summary(SVL_MAIN)
confint(SVL_MAIN)


#REPEAT WITH ALL SALS
all_sals_w_hatch$SPECIES<-relevel(all_sals_w_hatch$SPECIES, ref="RB")
all_sals_w_hatch$SVL2<-scale(all_sals_w_hatch$SVL)

SVL_MAIN_ALL<-glmmTMB(SVL2 ~ ELEV + SPECIES + (1|PAIR/SURVEY_ID/SAL_ID), 
                  family=gaussian, data=all_sals_w_hatch)
summary(SVL_MAIN_ALL)
confint(SVL_MAIN_ALL)


#secondary analyses (TAIL LOSS/HATCHLINGS)
salmeans$SPECIES<-relevel(salmeans$SPECIES,ref="RB")

TAIL_INT<-glmmTMB(tail ~ ELEV + SPECIES + ELEV:SPECIES + (1|PASS/PAIR/SURVEY_ID), 
                  data=salmeans, family="binomial")
summary(TAIL_INT)
confint(TAIL_INT)

#TAIL LOSS WITH INTERACTION DROPPED
TAIL_MAIN<-glmmTMB(tail ~ ELEV + SPECIES  + (1|PASS/PAIR/SURVEY_ID), 
                  data=salmeans, family="binomial")
summary(TAIL_MAIN)
confint(TAIL_MAIN)

table(salmeans$tail, salmeans$SPECIES)
table(salmeans$tail, salmeans$ELEV)
#no indication of a difference in tail loss, visual or otherwise

#ANALYSIS FOR HATCHLINGS (> OR < 30 mm SVL)
HATCH_INT<-glmmTMB(hatchling ~ ELEV + SPECIES + ELEV:SPECIES + (1|PASS/PAIR/SURVEY_ID), 
                  data=salmeans, family="binomial")
summary(HATCH_INT)

HATCH_MAIN<-glmmTMB(hatchling ~ ELEV + SPECIES  + (1|PASS/PAIR/SURVEY_ID), 
                   data=salmeans, family="binomial")
summary(HATCH_MAIN)
confint(HATCH_MAIN)

#more small ones at low elevation
table(salmeans$hatchling, salmeans$ELEV)



#survey means (temp and moisture) versus body condition (uses data surveymeans524)

datSM<-surveymeans524
summary(datSM)
datSM$ELEVATION<-as.factor(datSM$ELEVATION)

glmmTEMP<-glmmTMB(meanBC ~ meanTEMP + (1|SITE_ID), data=datSM)
summary(glmmTEMP)
confint(glmmTEMP)

glmmMS<-glmmTMB(meanBC ~ meanMS + (1|SITE_ID), data=datSM)
summary(glmmMS)
confint(glmmMS)

datSM$meanSVL3<-scale(datSM$meanSVL2)

glmmTEMP2<-glmmTMB(meanSVL3 ~ meanTEMP + (1|SITE_ID), data=datSM)
summary(glmmTEMP2)
confint(glmmTEMP2)

glmmMS2<-glmmTMB(meanSVL3 ~ meanMS + (1|SITE_ID), data=datSM)
summary(glmmMS2)
confint(glmmMS2)

#visualizing results for body condition and size

library(emmeans)
library(broom)

BC_emm <- tidy(emmeans(BC_MAIN, ~ ELEV | SPECIES), conf.int = TRUE)
# columns: ELEV, SPECIES, estimate, std.error, df, conf.low, conf.high

#this is FIGURE 3
ggplot() +
  geom_jitter(data = adult_all, aes(x = ELEV, y = BC),
              width = 0.15, alpha = 0.15, size = 1.5, color = "gray40") +
  geom_pointrange(data = BC_emm, aes(x = ELEV, y = estimate, ymin = conf.low, ymax = conf.high),
                  color = "black", size = 0.5, linewidth = 1) +
  facet_wrap(~ SPECIES) +
  labs(x = "Elevation", y = "Body Condition")+
  theme(
    axis.title = element_text(size = 14),
    axis.text  = element_text(size = 13),
    strip.text = element_text(size = 14))



SVL_emm <- tidy(emmeans(SVL_MAIN, ~ ELEV | SPECIES), conf.int = TRUE)
# columns: ELEV, SPECIES, estimate, std.error, df, conf.low, conf.high

#THIS IS FIGURE 4
ggplot() +
  geom_jitter(data = adult_all, aes(x = ELEV, y = SVL2),
              width = 0.15, alpha = 0.15, size = 1.5, color = "gray40") +
  geom_pointrange(data = SVL_emm, aes(x = ELEV, y = estimate, ymin = conf.low, ymax = conf.high),
                  color = "black", size = 0.5, linewidth = 1) +
  facet_wrap(~ SPECIES) +
  labs(x = "Elevation", y = "Snout-Vent Length") +
  theme(
    axis.title = element_text(size = 14),
    axis.text  = element_text(size = 13),
    strip.text = element_text(size = 14))

#THIS IS FIGURE 5A
ggplot(datSM, aes(x=meanTEMP, y=meanBC, color=ELEVATION))+
  geom_point(size=2)+
  scale_color_manual(values=c("LOW"="red", "HIGH"="blue"))+
  geom_smooth(method="lm", aes(group=1), color="black")+
  labs(x="Mean Soil Temp (°C)", y="Mean Body Condition")


ggplot(datSM, aes(x=meanTEMP, y=meanSVL2, color=ELEVATION))+
  geom_point(size=2)+
  scale_color_manual(values=c("LOW"="red", "HIGH"="blue"))+
  geom_smooth(method="lm", aes(group=1), color="black")+
  labs(x="Mean Soil Temp (°C)", y="Mean Snout-Vent Length (mm)")

#THIS IS FIGURE 5B
ggplot(datSM, aes(x=meanMS, y=meanBC, color=ELEVATION))+
  geom_point(size=2)+
  scale_color_manual(values=c("LOW"="red", "HIGH"="blue"))+
  geom_smooth(method="lm", aes(group=1), color="black")+
  labs(x="Mean Soil Moisture", y="Mean Body Condition")

ggplot(datSM, aes(x=meanMS, y=meanSVL2, color=ELEVATION))+
  geom_point(size=2)+
  scale_color_manual(values=c("LOW"="red", "HIGH"="blue"))+
  geom_smooth(method="lm", aes(group=1), color="black")+
  labs(x="Mean Soil Moisture", y="Mean Snout-Vent Length(mm)")+
  theme_minimal()
