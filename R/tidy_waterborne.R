#' Tidy the CDC waterborne (NORS) records into an outbreak-level data frame
#'
#' `waterborne` is a list of 66,713 records pulled from the CDC NORS API
#' (data.cdc.gov view 5xkq-dg7x). Each record is a named list whose fields vary
#' (15-21 fields). This function binds the records into one row per outbreak,
#' converts types, keeps waterborne outbreaks only (primary_mode == "Water")
#' and adds analysis-ready grouping variables.
#'
#' @param x the `waterborne` list, e.g. `data(waterborne, package = "finalproject")`
#' @param years integer vector of years to keep (default 2000:2015);
#'   use `NULL` to keep all years
#' @param water_only logical, keep only primary_mode == "Water" (default TRUE)
#' @return a tibble, one row per outbreak
#' @examples
#' data(waterborne, package = "finalproject")
#' wb <- tidy_waterborne(waterborne)
#' head(wb)
#' @export
tidy_waterborne <- function(x, years = 2000:2015, water_only = TRUE) {

  # 1. list of named lists -> one data frame; missing fields become NA
  df <- dplyr::bind_rows(lapply(x, tibble::as_tibble))
  names(df) <- sub("^:", "", names(df))          # drop API ":" prefix
  df <- dplyr::select(df, -dplyr::any_of(c("id", "version",
                                           "created_at", "updated_at")))

  # 2. types: counts to numeric, year/month to a Date (day unknown -> 1st)
  num_vars <- c("year", "month", "illnesses", "deaths", "hospitalizations",
                "info_on_hospitalizations", "info_on_deaths")
  df <- dplyr::mutate(df, dplyr::across(dplyr::any_of(num_vars), as.numeric))
  df$date <- as.Date(sprintf("%d-%02d-01", df$year, df$month))
  df$decade <- paste0(floor(df$year / 10) * 10, "s")

  if (water_only) df <- dplyr::filter(df, primary_mode == "Water")
  if (!is.null(years)) df <- dplyr::filter(df, year %in% years)

  # 3. geography: state.* vectors cover the 50 states only
  i <- match(df$state, datasets::state.name)
  df$region   <- as.character(datasets::state.region)[i]
  df$division <- as.character(datasets::state.division)[i]
  df$lon      <- datasets::state.center$x[i]
  df$lat      <- datasets::state.center$y[i]
  df$geo_type <- dplyr::case_when(
    !is.na(i)                        ~ "State",
    df$state == "District of Columbia" ~ "DC",
    df$state == "Multistate"         ~ "Multistate",
    TRUE                             ~ "Territory")

  # 4. grouping variables built from multi-valued ";" fields
  df$n_etiologies   <- lengths(strsplit(dplyr::coalesce(df$etiology, ""), ";"))
  df$agent_class    <- vapply(df$etiology, classify_agent, character(1))
  df$exposure_group <- vapply(df$water_exposure, classify_exposure, character(1))
  df$water_system   <- vapply(df$water_type, classify_water_type, character(1))
  df$confirmed      <- grepl("Confirmed", df$etiology_status)

  df$exposure_group <- factor(df$exposure_group, levels = c(
    "Drinking water", "Recreational - treated", "Recreational - untreated",
    "Other/Environmental", "Undetermined", "Multiple"))
  df$water_system <- factor(df$water_system, levels = c(
    "Community", "Noncommunity", "Individual/Private", "Bottled/Bulk",
    "Pool/Spa/Splash pad", "Natural water body", "Other", "Multiple",
    "Unknown", "Not reported"))

  # food-only fields (ifsac_category, food_vehicle, ...) are all NA for water
  df <- dplyr::select(df, dplyr::where(~ !all(is.na(.x))))

  dplyr::select(df, date, year, month, decade, state, geo_type, region,
                division, lon, lat, exposure_group, water_system,
                water_exposure, water_type, agent_class, etiology,
                n_etiologies, confirmed, setting, illnesses,
                hospitalizations, deaths, dplyr::everything())
}

# ---- helpers ---------------------------------------------------------------

# map a multi-valued string to one group; >1 distinct group -> "Multiple"
collapse_groups <- function(s, mapper, na_value) {
  if (is.na(s) || s == "") return(na_value)
  g <- unique(vapply(trimws(strsplit(s, ";")[[1]]), mapper, character(1)))
  if (length(g) > 1 && any(g == "Unknown")) g <- setdiff(g, "Unknown")
  if (length(g) == 1) g else "Multiple"
}

agent_one <- function(e) {
  dplyr::case_when(
    grepl("^Unknown$|^Unknown - [^C]|^Other", e, ignore.case = TRUE) ~ "Unknown",
    grepl(paste0("Legionella|Pseudomonas|Shigella|Escherichia|Campylobacter|",
                 "Salmonella|Vibrio|Mycobacterium|Leptospira|Francisella|",
                 "Yersinia|Plesiomonas|Aeromonas|Staphylococcus|Burkholderia|",
                 "Clostridium|Bacillus|Helicobacter|Enterococcus|Coliform|",
                 "Klebsiella|Citrobacter|Pantoea|Streptococcus|Providencia|Bacteri"), e) ~ "Bacteria",
    grepl(paste0("Cryptosporidium|Giardia|schistosom|Naegleria|Acanthamoeba|",
                 "Cyclospora|Entamoeba|Toxoplasma|Balamuthia|Blastocystis|",
                 "Dientamoeba|Endolimax|Amoeba"), e, ignore.case = TRUE) ~ "Parasite",
    grepl(paste0("virus|Hepatitis|Norovirus|Echovirus|Coxsackie"), e,
          ignore.case = TRUE) ~ "Virus",
    grepl(paste0("Chemical|Toxin|Chlor|Copper|Fluoride|Nitrate|Nitrite|Lead|",
                 "Bromine|Brom|Cyano|Algal|Acid|Ozone|Arsenic|Hydroxide|",
                 "Sodium|Benzene|Ethylene|Gasoline|Herbicide|Pesticide|",
                 "Selenium|Iron|Zinc|Sulf|Carbon|Phenol|Polyphosphate|",
                 "Microcystis|Microcystin|Microcoleus|Diesel|Oil|Solvent|Chromium|",
                 "acrylate|Soap|Detergent|Morpholine|Kerosene|Toxaphene|Alkaline|",
                 "Cleaning|Toluene|Xylene|byproduct"), e, ignore.case = TRUE)
      ~ "Chemical/Toxin",
    TRUE ~ "Other")
}
classify_agent <- function(s) collapse_groups(s, agent_one, "Unknown")

exposure_one <- function(e) {
  dplyr::case_when(
    e == "Drinking water"                  ~ "Drinking water",
    e == "Recreational water -- treated"   ~ "Recreational - treated",
    e == "Recreational water -- untreated" ~ "Recreational - untreated",
    e == "Other/Environmental water"       ~ "Other/Environmental",
    e == "Undetermined water"              ~ "Undetermined",
    TRUE                                   ~ "Unknown")
}
classify_exposure <- function(s) collapse_groups(s, exposure_one, "Undetermined")

water_type_one <- function(w) {
  dplyr::case_when(
    w == "Community"                                     ~ "Community",
    w %in% c("Non-Transient Non-Community",
             "Transient Noncommunity")                   ~ "Noncommunity",
    w == "Individual/Private"                            ~ "Individual/Private",
    w %in% c("Commercially-Bottled", "Bulk Water Purchase") ~ "Bottled/Bulk",
    grepl("Pool|Hot Tub|Splash Pad|Water Slide", w)      ~ "Pool/Spa/Splash pad",
    grepl("Lake|River|Ocean|Pond|Spring", w)             ~ "Natural water body",
    w == "Other"                                         ~ "Other",
    TRUE                                                 ~ "Unknown")
}
classify_water_type <- function(s) {
  # "Hot Tub/Spa/Whirlpool, Hot Spring" uses a comma, not ";"
  if (!is.na(s)) s <- gsub(", Hot Spring", ";Hot Spring", s)
  collapse_groups(s, water_type_one, "Not reported")
}
