#### Load libraries ####

library(tidyverse)
library(factoextra)
library(FactoMineR)


#### Data cleanup ####

#Setseed for reproducibility
set.seed(1360)
data <- read.csv("d60_cd8_serology_data.csv", header = T, na.strings = "na", stringsAsFactors = FALSE)

#Turn metadata cols into factor type
data[,c(2:9)] <- lapply(data[,c(2:9)], factor)

#Need to do some data manipulation to get various serology panels to match up. The oldest data I have from Jess (published in her CHM 2021 paper) has a combined MAV1+2 target, where as newer panels separate MAV1 and MAV2. Older panels test for MNV, but it looks like newer panels stopped testing for it. Older panels tested for multiple parvovirus targets separately: MPV.1, MPV.2, MPV.5 and NS.1. Newer panels only use NS.1 to test for parvoviruses, and aggregate the results into a single MPV target. Only newer panels tested for ectromelia (ECTRO), so that is missing from old panels. Older panels are also missing data from Filobacterium rodentium (CARB).

#To handle this, I will drop the MNV, ECTRO, and CARB columns from the analysis (can't use columns with incomplete data). For MAV and MPV, I will do some data manipulation. Any old panel data that is positive or equivalent for MPV.1, MPV.2, MPV.5 or NS.1 I'll add a positive result for the MPV column (raw data reads NA in this column). And any new panel data that reads positive for MAV1 or MAV2 I'll add a positive result for the MAV1.2 column (raw data reads NA in this column).

#Convert the Positive and Equivalent values to number 1 and negative values as 0, convert to numeric type.
pathogen.cols <- 11:34 #Define which column indices contain serology data

data[, c(pathogen.cols)] <- sapply(data[, c(pathogen.cols)], function(x) gsub("Pos|Equiv","1",x)) #Change "positive" or "equivalent" to 1
data[, c(pathogen.cols)] <- sapply(data[, c(pathogen.cols)], function(x) gsub("Neg", "0", x)) #Change "negative" to 0
data[, c(pathogen.cols)] <- sapply(data[, c(pathogen.cols)], function(x) gsub("IN", "0", x)) #Change "IN" to 0
data[, c(pathogen.cols)] <- sapply(data[, c(pathogen.cols)], as.numeric) #Change the data type to numeric for analysis


#Create global variables for MAV and Parvovirus seropositivity
data <- data %>%
  mutate(MAV_global = case_when(MAV1 == 1 | MAV2 == 1  ~ 1, #If MAV1 or MAV2 are positive, replace MAV_global with 1
                                MAV1 == 0 & MAV2 == 0 ~ 0, #If both MAV1 and MAV2 are negative, replace MAV_global with 0
                                TRUE ~ MAV1.2), #Otherwise (if MAV1 and MAV2 are NA), use the result from MAV1.2
         PARV_global = case_when(MPV.1 == 1 | MPV.2 == 1 | MPV.5 == 1 | NS.1 == 1 ~ 1, #If any of the MPV "separate" markers are 1, replace PARV_global with 1
                                 MPV.1 == 0 & MPV.2 == 0 | MPV.5 == 0 & NS.1 == 0 ~ 0, #If all of the MPV "separate" markers are 0, replace PARV_global with 0
                                 TRUE ~ MPV)) %>% #Otherwise (cases where the "separate" markers are NA), use the result from MPV
  select(-c(MAV1.2, MAV1, MAV2, MPV.1, MPV.2, MPV.5, NS.1, MPV, ECTRO, `CARB..F..rodentium.`, Anti_Ig, Published_in_CHM, MNV)) %>% #Remove unecessary serology columns, and columns for inconsistently tested pathogens (MNV, ECTRO, F. rodentium)
  mutate(date_cohousing = as.character(date_cohousing),
         year = case_when(!is.na(date_cohousing) ~ paste0("20", str_sub(date_cohousing, start = -2)),
                          TRUE ~ date_cohousing),
         year = factor(year),
         month = case_when(!is.na(date_cohousing) ~ str_split_i(date_cohousing, "/", 1)),
         season = case_when(month %in% c("3", "4", "5") ~ "spring",
                            month %in% c("6", "7", "8") ~ "summer",
                            month %in% c("9", "10", "11") ~ "fall",
                            month %in% c("12", "1", "2") ~ "winter",
                            TRUE ~ month),
         season = factor(season, levels = c("winter", "spring", "summer", "fall")))

#subset data to get rid of the pet store mouse serology
coh <- data[-grep("Petstore", data$mouse_type), ] %>%
  droplevels()

#Extract the columns related to the presence/absence serology data
coh_serology <- coh[,c(11:25)]

#Calculate distance matrix of samples
coh_serology.dist <- dist(coh_serology, method = "binary")

#Perform multidimentional scaling to represent distance matrix in an X-Y axis
mds <- cmdscale(coh_serology.dist, eig = TRUE, k = 2)

#Create new dataframe for graphing
graph_data <- as.data.frame(mds$points) %>% #Extract mds coordinates
  bind_cols(CD44 = coh$d60_percent_CD44, #add CD44 data
            cage = coh$cage, #Add cage
            mouse_type = coh$mouse_type, #Add mouse type (balb/c, b6, fomite)
            year = coh$year,
            season = coh$season) %>%
  dplyr::mutate(year = as.character(year),
                year = ifelse(is.na(year), "Unknown", year),
                year = as.factor(year))

#### MDS ####

#MDS plot of serology data. Distances represent similarity in past exposure to 18 pathogens. Jittering of points has been added so you can see all the points, since many mice had identical serological profiles. Jittering here will not exactly reproduce the figure in the paper

ggplot(data = graph_data, aes(x = V1, y = V2)) +
  geom_jitter(width = 0.02, height = 0.02, size = 1, aes(color = year), alpha = 0.5) +
  scale_color_manual(name = "Year", values = c("#F8766D", "#CD9600", "#7CAE00", "#00BE67", "#00BFC4", "#00A9FF", "#C77CFF", "#FF61CC", "gray"))+
  labs(title = "Serology vs year MDS") +
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.text = element_text(size = 14),
        axis.title = element_text(size = 14),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        axis.line = element_line(colour = "black"))

#### T cell activation seasonality ####

ggplot(graph_data %>%
         filter(!is.na(season)) %>%
         group_by(season) %>%
         summarise(mean = mean(CD44),
                   sd = sd(CD44)),
       aes(x = season, y = mean, fill = season)) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = mean-sd, ymax=mean+sd), width = 0.2) +
  scale_fill_manual(values = c("#00A9FF", "#FF99FF", "#7CAE00", "#CD9600"))+
  labs(title = "Average CD44% by season",
       x = "Season",
       y = "Average CD44%")+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none")

#### Pathogen richness seasonality #### 

ggplot(coh %>%
         filter(!is.na(season)) %>%
         mutate(total_positive = rowSums(across(CPIL:PARV_global) == "1", na.rm = TRUE)) %>%
         group_by(season) %>%
         summarise(mean = mean(total_positive),
                   sd = sd(total_positive)),
       aes(x = season, y = mean, fill = season)) +
  geom_bar(stat = "identity") +
  geom_errorbar(aes(ymin = mean-sd, ymax=mean+sd), width = 0.2) +
  scale_fill_manual(values = c("#00A9FF", "#FF99FF", "#7CAE00", "#CD9600"))+
  labs(title = "Average # of seropositive pathogens by season",
       subtitle = "Contains B6 cohoused, Balb/c cohoused, and B6 male fomite\nUpdated July 2025",
       x = "Season",
       y = "Average pathogen richness")+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none")
