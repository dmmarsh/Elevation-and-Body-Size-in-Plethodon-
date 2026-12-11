library(ggplot2)
library(glmmTMB)

#analysis of ibutton temperature data
tempdat<-MarchtoMay_Temps
summary(tempdat)
tempdat$ELEV<-as.factor(tempdat$ELEV)
tempdat$SITE<-as.factor(tempdat$SITE)

#some quick visualizations, not used in paper
ggplot(tempdat, aes(ELEV, Mean_Temperature))+
  geom_boxplot()+
  labs(x="Elevation", y="Mean Spring Temperature")

ggplot(tempdat, aes(ELEV, Mean_High_Temperature))+
  geom_boxplot()+
  labs(x="Elevation", y="Mean High Temperature")+
  
ggplot(tempdat, aes(ELEV, Mean_Low_Temperature))+
  geom_boxplot()+
  labs(x="Elevation", y="Mean Low Temperature")+

#correlations of different temp readings
cor(tempdat$Mean_Temperature, tempdat$Mean_High_Temperature)
cor(tempdat$Mean_Temperature, tempdat$Mean_Low_Temperature)
cor(tempdat$Mean_Low_Temperature, tempdat$Mean_High_Temperature)

#models for temp differences across elevations
glmm_temp1<-glmmTMB(Mean_Temperature ~ ELEV + (1|SITE), data=tempdat)
summary(glmm_temp1)
confint(glmm_temp1)

glmm_temp2<-glmmTMB(Mean_High_Temperature ~ ELEV + (1|SITE), data=tempdat)
summary(glmm_temp2)
confint(glmm_temp2)

glmm_temp3<-glmmTMB(Mean_Low_Temperature ~ ELEV + (1|SITE), data=tempdat)
summary(glmm_temp3)
confint(glmm_temp3)

