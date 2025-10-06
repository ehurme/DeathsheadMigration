# NSD
library(tidyverse)
library(janitor)
library(move2)
library(move)

jaman <- c('9EADEC',
          '9ED37D',
          '9EB5B7',
          '9ECDDE',
          '9EB5BA')

df <- read.csv("../../../Downloads/05_10_2025_records.csv", sep = ";") %>% clean_names()
df <- read.csv("../../../Dropbox/MPI/Moths/Data/wildcloud/03_10_2025_records.csv", sep = ";") %>% clean_names()
df$timestamp <- dmy_hms(df$time_utc)
df$pressure_mbar <- as.numeric(df$pressure_mbar)
df <- df %>% filter(timestamp > ymd("2025-08-15"))

sea_level_pressure <- 1013.25
df$altitude <- 44330 * (1 - (as.numeric(df$pressure_mbar / sea_level_pressure)^(1 / 5.255)))

df <- df %>%
  rowwise() %>%
  mutate(vedba_sum = sum(c_across(starts_with("ve_"))  %>% as.numeric(), na.rm = TRUE),
         avg_temp = mean(c_across(starts_with("avg"))  %>% as.numeric(), na.rm = TRUE))

ggplot(df %>% filter(altitude < 5000), #, device == "9ED37D"),
       aes(timestamp, altitude, col = device, size = vedba_sum))+
  geom_point()+facet_wrap(~device)+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))+
  theme(legend.position = "none")


df_long <- df %>%
  pivot_longer(
    cols = c(starts_with("ve_dba_"), starts_with("avg_temp_")),
    names_to = c("metric", "time_window"),
    names_pattern = "(ve_dba|avg_temp)_(\\d+)",
    values_to = "value",
    values_drop_na = TRUE
  ) %>%
  mutate(
    time_window = as.numeric(time_window),
    timestamp = timestamp - lubridate::minutes(36 * time_window),
    metric = recode(metric,
                    "ve_dba" = "vedba",
                    "avg_temp" = "temperature")
  ) %>%
  pivot_wider(
    names_from = metric,
    values_from = value
  )
df_long$vedba <- as.numeric(df_long$vedba)
df_long$temperature <- as.numeric(df_long$temperature)
# ggplot(df_long, aes(vedba, altitude, col = device))+geom_point()
# ggplot(df_long %>% filter(vedba > 10), aes(x = vedba))+geom_histogram()



ggplot(df_long[order(df_long$timestamp),] %>%
         filter(timestamp > ymd("2025-09-29")),
                # device == "9ED37D"),
       aes(timestamp, vedba, col = device))+geom_path()+
  facet_wrap(~device)+
  theme(legend.position = "none")+
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
  # geom_vline(xintercept = Sys.time()- 3600*24)

ggplot(df_long[order(df_long$timestamp),] %>%
         filter(timestamp > ymd("2025-09-15")),
       aes(timestamp, temperature, col = device))+geom_path()+
  facet_wrap(~device)+
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))

ggplot(df_long[order(df_long$timestamp),],
       aes(hour(timestamp-12*3600)+minute(timestamp)/60,
           vedba, col = device))+
  geom_point()+
  theme(legend.position = "none")
# geom_path()

# First, ensure we have the correct long format with both vedba and temperature
df_long <- df %>%
  pivot_longer(
    cols = matches("^(ve_dba|avg_temp)_\\d+"),
    names_to = c("metric", "time_window"),
    names_pattern = "(ve_dba|avg_temp)_(\\d+)",
    values_to = "value",
    values_drop_na = TRUE
  ) %>%
  mutate(
    time_window = as.numeric(time_window),
    timestamp = timestamp - lubridate::minutes(36 * time_window),
    metric = recode(metric,
                    "ve_dba" = "vedba",
                    "avg_temp" = "temperature")
  ) %>%
  pivot_wider(
    names_from = metric,
    values_from = value
  )

# Now summarize time above VeDBA 10 per day per bat
time_flying <- df_long %>%
  mutate(
    date = as.Date(timestamp-12*3600),
    # Assuming you have a 'bat_id' column - if not, you'll need to add one
    # If you don't have bat_id, you'll need to modify this grouping
  ) %>%
  group_by(device, date) %>%
  summarise(
    n = n(),
    time_flying_minutes = sum(vedba > 25, na.rm = TRUE) * 36,
    # Multiply by 36 because each reading represents a 36-minute window
    time_flying_hours = time_flying_minutes / 60,
    .groups = "drop"
  )


ggplot(time_flying, aes(date, time_flying_hours, col = device, size = n))+
  geom_jitter(width = 0.1, height = 0)+
  ylab("flight time (hours)")+geom_path(size = 0.1)+
  theme(legend.position = "none")+
  geom_vline(xintercept = as.Date(Sys.time()- 3600*24))

hist(time_flying$time_flying_minutes/60, breaks = 20)




df$tag_id <- df$device
df$latitude <- sapply(strsplit(df$position, ","), "[", 1) %>% as.numeric()
df$longitude <- sapply(strsplit(df$position, ","), "[", 2) %>% as.numeric()

ggplot()+
  geom_sf(data = rnaturalearth::ne_countries(scale = 10))+
  geom_path(data = df, aes(longitude, latitude, col = device), linewidth = 1)+
  xlim(c(2, 13))+ylim(c(41, 49))+
  theme_bw()+
  theme(legend.position = "none")

DF <- df[!is.na(df$latitude),]
DF <- DF[order(DF$tag_id, DF$timestamp),]

m1 <- move::move(x = DF$longitude, y = DF$latitude,
                 time = DF$timestamp,
                 animal = DF$tag_id,
                 proj = CRS("+proj=longlat +ellps=WGS84"))
m1$vedba_sum <- DF$vedba_sum
m1$altitude <- DF$altitude
plot(m1)
m1$speed <- unlist(lapply(speed(m1),c, NA ))

ggplot(m1 %>% as.data.frame(),
       aes(speed, vedba_sum, col = trackId))+
  geom_point()+
  xlab("speed (m/s)")+ylab("VeDBA (3 hr sum)")+
  theme_bw()+
  theme(legend.position = "none")


m <- move2::mt_as_move2(x = df[!is.na(df$latitude),],
                        track_id_column = "device",
                        time_column = "timestamp",
                        coords = c("longitude", "latitude"))
m <- m[order(m$timestamp),] %>% sf::st_set_crs(4326L)
m <- m[order(mt_track_id(m)),]


m %>% group_by("device") %>%  mt_speed(units = "km/h") %>% hist(breaks = 40)

m %>% group_by("device") %>%  mt_distance(units = "km") %>% hist()
plot(m)

m$distance <- m %>% group_by("device") %>%  mt_distance(units = "km")

ggplot(m, aes(distance, vedba_sum))+geom_point()

displacement <- st_distance(x = bats_master$geometry[idx],
                            y = capture_location$geometry,
                            by_element = TRUE)