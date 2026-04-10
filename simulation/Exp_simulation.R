library(tidyverse)
library(data.table)

# Front range county code
fips_fr <- c("069", # Larimer
             "123", # Weld
             "013", # Boulder
             "031", # City of denver
             "005", # Arapahoe
             "059", # Jefferson County
             "001", # Adams
             "035", # Douglas
             "014", # City and County of Broomfield
             "039", # Elbert County
             "093", # Park County
             "019", # Clear Creek County
             "047", # Gilpin County
             "041", # El Paso County
             "119", # Teller County
             "043", # Fremont County
             "101"  # Pueblo County
)

# function to download one year of data
download1year <- function(year, poll, county){
  # download and read data
  temp <- tempfile()
  filename <- paste0("daily_",poll,"_",year)
  download.file(paste0("https://aqs.epa.gov/aqsweb/airdata/",filename,".zip"), temp )
  datain <- read_csv(unz(temp, paste0(filename,".csv")))
  
  # filter to Larimer County Colorado
  datain <- datain %>% 
    filter(`State Name`== "Colorado" & `County Code` == county) %>%
    select(`State Name`, `County Name`, `Site Num`, `Date Local`, `Arithmetic Mean`, `City Name`, `Local Site Name`, `Address`) %>%
    mutate(Exposure = poll) %>% 
    mutate(WOC = as.numeric(week(`Date Local`))) %>% 
    # mutate(MOC = as.numeric(month(`Date Local`))) %>% 
    mutate(YOC = as.numeric(year(`Date Local`))) %>% 
    drop_na()
  
  return(datain)
}

# loop through and download all years
lp_exp <- NULL
# 88101: PM2.5
# TEMP: Temperature
# 44201: Ozone
# 42401: SO2
# 42601: NO2
exp_poll <- c(88101, "TEMP", 44201, 42401, 42101, 42602) # Specify exposure to sample
year_start <- 2000
year_end <- 2020

for(year in year_start:year_end){
  for(county in fips_fr){
    for(exp in exp_poll){
      lp_exp <- bind_rows(lp_exp, download1year(year, poll = exp, county = county))
    }
  }
}

# rename without spaces in column names
colnames(lp_exp) <- c("State","County","SiteNum","Date","Mean","City","SiteName","Address", "Poll", "WOC", "YOC")
write.csv(lp_exp, "/Users/seongwonim/Google Drive/Ander/HDLMM/DataAnalysis_HDLM/co_exp_2000-20.csv")


# read csv
lp_exp <- read.csv("/Users/seongwonim/Google Drive/Ander/HDLMM/DataAnalysis_HDLM/co_exp_2000-20.csv")

# Check the available dates and exposure
lp_exp %>% group_by(County, Poll) %>% mutate(Date = paste0(WOC, "-", YOC)) %>% 
  ggplot(aes(x = Poll, y = Date)) + 
    geom_point(size = 0.1) + 
    facet_wrap(~County, ncol = 3) +
    theme_bw() +
    coord_flip()


# 2000-2020
# TEMP, 88101, 44201
# Adams, Arapahoe, Denver, Douglas, Larimer, El Paso
county_fr <- unique(lp_exp$County)

# Calculate weekly average
lp_wk <- lp_exp %>% 
            #filter(County %in% c("Adams", "Arapahoe", "Denver", "Douglas", "Larimer", "El Paso")) %>% 
            filter(YOC %in% 2000:2020) %>% 
            filter(Poll %in% c("TEMP", 88101, 44201)) %>% 
            group_by(County, Poll, YOC, WOC) %>% 
              summarize(Avg = mean(Mean))

# Sample 
sample_conceptions <- function(n = 100, lag = 40, exp_vec, start_date, end_date){
  date_vec <- rep(NA, n)
  cty_vec <- rep(NA, n) 
  date_cty_vec <- rep(NA, n) # Vector to avoid duplicate
  exp_mtx <- matrix(NA, nrow = n, ncol = lag*length(exp_vec))
  
  # Progress bar
  collected = 1
  prog_bar <- txtProgressBar(min = 0, max = n, style = 3)
  while(collected <= n){
    # Sample a conception date
    random_date <- sample(seq(ymd(start_date), ymd(end_date), by = "days"), 1) # Start year + 1 to avoid index OOB
    random_week <- as.numeric(week(random_date))
    random_year <- as.numeric(year(random_date))
    random_county <- sample(county_fr, 1)
    
    # Check if total lags preceding the date is available for all exposures
    flag = TRUE
    
    # Check duplicate
    random_date_county <- paste0(random_date, random_county) 
    if(random_date_county %in% date_cty_vec){
      flag = FALSE 
    }
    
    # 3 Exposures per county
    for(exp in 1:length(exp_vec)){
      exposure = exp_vec[exp]
      exp_wk <- lp_wk %>% filter(Poll == exposure & County == random_county)
      random_row <- which(exp_wk$WOC == random_week & exp_wk$YOC == random_year)
      
      if(random_row <= lag || identical(random_row, integer(0))){
        flag = FALSE
        break
      }
      
      # If the exposure is available for all lags, save the county and exposure weekly mean
      if(exp_wk[random_row-lag, "WOC"] == week(ymd(random_date) - weeks(lag)) & 
         exp_wk[random_row-lag, "YOC"] == year(ymd(random_date) - weeks(lag))){
        
        date_vec[collected] <- random_date
        cty_vec[collected] <- random_county
        date_cty_vec[collected] <- random_date_county
        exp_mtx[collected, ((exp-1)*lag + 1):((exp*lag))] <- exp_wk$Avg[(random_row-lag):(random_row-1)]
      } else { # If it is missing at least a single exposure, set false flag
        flag = FALSE
        break
      }
    }
  
    if(flag){ 
      collected = collected + 1
    } 
    
    # You can also add a message to the progress bar
    setTxtProgressBar(prog_bar, collected, label = paste("Progress:", collected, "/", n))

  }
  
  close(prog_bar)
  
  colnames(exp_mtx) <- c(sapply(exp_vec, function(x) paste0(x, "_", 1:lag))[, 1],
                         sapply(exp_vec, function(x) paste0(x, "_", 1:lag))[, 2],
                         sapply(exp_vec, function(x) paste0(x, "_", 1:lag))[, 3])
  
  return(list("Date" = as.Date(date_vec), 
              "County" = cty_vec, 
              "Exposure" = exp_mtx))
}

exposure_sim <- sample_conceptions(n = 10000, 
                                   lag = 37,
                                   exp_vec = unique(lp_wk$Poll),
                                   start_date = '2001-01-01', 
                                   end_date = '2020-12-31')

coExp <- exposure_sim$Exposure


