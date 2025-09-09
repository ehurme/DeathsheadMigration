 # moth occurrence

library(data.table)
library(tidyverse)
library(rinat)
library(rnaturalearth)

df <- fread("../../../Dropbox/MPI/Moths/Data/GBIF/20250509/0023226-250426092105405.csv")
df$month
df

plot(df$decimalLongitude, df$decimalLatitude, col = df$month)

ggplot(df, aes(decimalLongitude, decimalLatitude, col = month))+
  geom_point()+
  scale_color_viridis_c()

# inaturalist
deathshead <- get_inat_obs(taxon_name = "Death's-head Hawkmoth")

deathshead <- get_inat_obs(taxon_name = "Acherontia atropos", quality = "research", maxresults = 10000)

deathshead <- deathshead %>% mutate(datetime = ymd_hms(datetime))
plot(deathshead$datetime, deathshead$datetime %>% month())
ggplot()+
  geom_sf(data = countries110)+
  geom_point(data = deathshead,
             aes(longitude, latitude,
                 col = month(ymd_hms(datetime))))+
  scale_color_gradientn(colours = c("yellow", "green", "blue", "red", "yellow"))+
  xlim(c(-20,60))+ylim(c(-40,60))

ggplot(deathshead, aes(datetime %>% month %>% factor, latitude))+geom_violin()


deathshead_larva <- get_inat_obs(taxon_name = "Acherontia atropos", query = "larva", maxresults = 10000)

ggplot()+
  geom_sf(data = countries110)+
  geom_point(data = deathshead_larva,
             aes(longitude, latitude, col = month(ymd_hms(datetime))))+
  scale_color_viridis_c()+
  xlim(c(-20,60))+ylim(c(-40,60))
