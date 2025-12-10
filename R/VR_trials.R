# VR trials
## long migration

library(tidyverse)
library(data.table)
library(plotly)
library(roll)

vr1 <- fread("../../../Dropbox/MPI/Moths/Data/VR/20251008_203800/20251008_203800_Choice_Migration_VR1_.csv", sep = ",", fill = TRUE)
vr1 <- na.omit(vr1)
vr1

vr1$SensPos <- vr1$SensPosX - vr1$SensPosY
vr1$SensPosAvg <- zoo::rollmean(vr1$SensPos, k = 1000, na.pad = TRUE)

vr1$SensPosXSD <-
  zoo::rollapply(vr1$SensPosX, width = 100, FUN = sd, na.pad = TRUE)
vr1$SensPosYSD <-
  zoo::rollapply(vr1$SensPosY, width = 100, FUN = sd, na.pad = TRUE)
hist(vr1$SensPosXSD)

p1 <- ggplot(vr1 %>% filter(SensPosXSD > 0.3),#[1:10000,],
             aes(GameObjectPosX, GameObjectPosZ, col = factor(CurrentTrial)))+
  geom_point(alpha = 0.1)+
  facet_wrap(~ConfigFile)+ #+CurrentTrial, nrow = 2)+
  ggtitle("20250926_234817_Choice_Migration_VR1_")+
  theme_bw()+
  theme(legend.position = "none")
p1

idx <- 100800:110000
idx <- 1:100000
with(vr1[idx,], plot(GameObjectPosX, GameObjectPosZ, type = "l", asp  = 1 ))
with(vr1[idx,], plot(`Current Time`, SensPosY, type = "l"))
with(vr1[idx,], lines(`Current Time`, SensPosX, type = "l", col = 2))
with(vr1[idx,], plot(`Current Time`, SensPosXSD, type = "l", col = 2))
with(vr1[idx,], lines(`Current Time`, SensPosYSD, type = "l", col = 3))

with(vr1[1:500000,], plot(`Current Time`, SensPosAvg, type = "l"))
abline(h = c(-.1, 0, .1))

ggplot(vr1, #[1:400000,],
       aes(`Current Time`, SensPosAvg,
                col = paste(CurrentTrial, ConfigFile)))+
  geom_path()+
  ggtitle("VR1 2025-10-02")


vr2 <- fread("../../../Dropbox/MPI/Moths/Data/VR/20251014_200842_Choice_Migration_VR/20251014_200842_Choice_Migration_VR2_.csv",
             sep = ",", fill = TRUE)
vr2 <- na.omit(vr2)

vr2$SensPos <- vr2$SensPosX - vr2$SensPosY
vr2$SensPosAvg <- zoo::rollmean(vr2$SensPos, k = 1000, na.pad = TRUE)

vr2$SensPosXSD <-
  zoo::rollapply(vr2$SensPosX, width = 100, FUN = sd, na.pad = TRUE)
vr2$SensPosYSD <-
  zoo::rollapply(vr2$SensPosY, width = 100, FUN = sd, na.pad = TRUE)

ggplot(vr2, #[1:400000,],
       aes(`Current Time`, SensPosAvg,
           col = paste(CurrentTrial, ConfigFile)))+
  geom_path()+ggtitle("VR2 2025-10-02")

idx <- 900:10000
with(vr2[idx,], plot(GameObjectPosX, GameObjectPosZ, type = "l", asp  = 1 ))
with(vr2[idx,], plot(SensPosX, SensPosY, col = rgb(0,0,0,.1)))
with(vr2[idx,], plot(`Current Time`, SensPosY, type = "l"))
with(vr2[idx,], lines(`Current Time`, SensPosX, type = "l", col = 2))

p2 <- ggplot(vr2 %>% filter(SensPosXSD > 0.3),#[1:10000,],
             aes(GameObjectPosX, GameObjectPosZ, col = factor(CurrentTrial)))+
  geom_point(alpha = 0.1)+
  facet_wrap(~ConfigFile)+ #+CurrentTrial, nrow = 2)+
  ggtitle("20250926_234817_Choice_Migration_VR1_")+
  theme_bw()+
  theme(legend.position = "none")
p2

p3 <- ggplot(vr2 %>% filter(SensPosXSD > 0.3),#[1:10000,],
             aes(GameObjectPosX, GameObjectPosZ, col = factor(CurrentTrial)))+
  geom_point(alpha = 0.1)+
  facet_wrap(~ConfigFile + CurrentTrial, nrow = 2)+
  theme_bw()+
  theme(legend.position = "none")
p3


p2 <- ggplot(vr2, #%>% filter(GameObjectPosY < -500),
       aes(GameObjectPosX, GameObjectPosZ,
           col = factor(CurrentTrial)))+
  geom_path()+
  # scale_color_viridis_c()+
  facet_wrap(~ConfigFile)+ #+CurrentTrial, nrow = 2)+
  ggtitle("20250926_234817_Choice_Migration_VR2_")+
  theme_bw()+
  theme(legend.position = "none")
p2

ggpubr::ggarrange(p1, p2)

pl2 <- plot_ly(data = vr2, x = ~GameObjectPosX,
               y = ~GameObjectPosZ,
               color = ~CurrentTrial)
pl2

ggplot(vr2 %>% filter(GameObjectPosY < -500,
                      ConfigFile == "choice_____agl1000.json",
                      CurrentTrial == 4),
       aes(GameObjectPosX, GameObjectPosY, col = `Current Time`))+
  geom_path()+
  coord_equal()+
  theme_bw()
ggplot(vr2 %>% filter(GameObjectPosY < -500,
                      ConfigFile == "choice__SM_agl1000.json",
                      CurrentTrial == 4),
       aes(GameObjectPosX, GameObjectPosY, col = `Current Time`))+
  geom_path()+
  coord_equal()+
  theme_bw()
