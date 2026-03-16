#----- Script descriptif des elite survivors du CHB -----

#----- Chargement des packages -----

library(broom)
library(dplyr)
library(forcats)
library(forestplot)
library(ggplot2)
library(ggpubr)
library(gtsummary)
library(gt)
library(haven)
library(lubridate)
library(paletteer)
library(purrr)
library(readxl)
library(splines)
library(stringr)
library(survival)
library(survminer)
library(tibble)
library(tidyr)
library(janitor)

#----- Importation des datasets -----
data_source <- read_excel("data CHB BBE.xlsx", sheet = 1, n_max = 3891)
age_data <- read_excel("data CHB BBE.xlsx", sheet = 2, n_max = 3891)
biopsy_data <- read_excel("Data biopsies CHB.xlsx", sheet = 1, n_max = 7606)

#----- Fusion des datasets -----
#Fusion data_source et age_data selon les colonnes communes REC_TX_DT, TFL_LASTUPDATE et REC_AGE_AT_TX
age_data <- age_data %>%
  mutate(
    REC_TX_DT = as.Date(REC_TX_DT),
    TFL_LASTUPDATE = as.Date(TFL_LASTUPDATE),
    REC_AGE_AT_TX = as.numeric(REC_AGE_AT_TX)
  )

data_source <- data_source %>%
  mutate(
    REC_TX_DT = as.Date(REC_TX_DT),
    TFL_LASTUPDATE = as.Date(TFL_LASTUPDATE),
    REC_AGE_AT_TX = as.numeric(REC_AGE_AT_TX)
  )

data_CHB_source_age <- left_join(
  data_source,
  age_data,
  by = c("REC_TX_DT", "TFL_LASTUPDATE", "REC_AGE_AT_TX")
)

#Fusion data_CHB_source_age et biopsy_data selon les colonnes communes NOM, PRENOM et REC_BIRTH_DT
biopsy_data <- biopsy_data %>%
  mutate(
    NOM = toupper(trimws(NOM)),
    PRENOM = toupper(trimws(PRENOM)),
    REC_BIRTH_DT = as.Date(as.numeric(REC_BIRTH_DT), origin = "1899-12-30")
  )
data_CHB_source_age <- data_CHB_source_age %>%
  mutate(
    NOM = toupper(trimws(NOM)),
    PRENOM = toupper(trimws(PRENOM)),
    REC_BIRTH_DT = as.Date(REC_BIRTH_DT)
  )

biopsy_data_filtered <- biopsy_data %>%
  semi_join(
    data_CHB_source_age,
    by = c("NOM", "PRENOM", "REC_BIRTH_DT")
  )

data_CHB_ES <- data_CHB_source_age %>%
  left_join(
    biopsy_data_filtered,
    by = c("NOM", "PRENOM", "REC_BIRTH_DT"),
    relationship = "many-to-many"
  )

data_CHB_ES <- data_CHB_ES %>%
  janitor::clean_names()

#----- Création d'une variable d'identification tx_id -----
data_CHB_ES <- data_CHB_ES %>%
  group_by(nom, prenom, rec_birth_dt) %>%
  mutate(tx_id = cur_group_id()) %>%
  ungroup()

#----- Sélection et mise en forme des données -----

data_CHB_ES <- data_CHB_ES %>%
  select(tx_id, nom, prenom, rec_gender, rec_birth_dt, abo_receveur, rec_age_at_tx, rec_tx_dt, mult_tx, type_greffe_mutiple,
         rec_hgt_cm, rec_wgt_kg, bmi, tfl_lastupdate, survie_greffon_annee, survie_greffon_1_annee,
         survie_greffon_3_annee, survie_greffon_5_annee, survie_greffon_10_annee, survie_greffon_15_annee, survie_greffon_20_annee,
         survie_greffon_25_annee, survie_greffon_30_annee_27, age_donneur_au_prelevement,
         graft_cumulated_age, d_age_rec_donneur, age_cumule_greffon_70_aa, age_cumule_greffon_80_aa, age_cumule_greffon_90_aa, 
         age_cumule_greffon_100_aa, cause_s_deces_receveur, etat_du_donneur, don_gender, don_hgt_cm, don_wgt_kg,
         don_cod, abo_donneur, recipient_age_group, don_age, donor_age_group, graft_surv_days, tfl_graft_status_y, graft_failure,
         biopsy_dt, biopsy_number, subnormal, steatosis, steatose_q, fibrose, fibrosis, cirrhosis, ductopenia, ducto_count, 
         endothelitis, steatofibrosis, hnr, mvo, hep_art_thrombosis, normal_liver_function, rejection, chronic_rejection, 
         acute_rejection, auto_immune, chronic_hepatitis, lobular_hepatitis, vhe, biliary_obstacle, sinusoide_atteinte, 
         banff)

#Inclure uniquement les greffons avec âge cumulé >= 90 ans
data_CHB_ES <- data_CHB_ES %>%
  filter(age_cumule_greffon_90_aa == "Oui")

#Renommer les valeurs de rec_gender et don_gender dans l'affichage 
#F = Women et M = Men
data_CHB_ES <- data_CHB_ES |> 
  mutate(rec_gender = case_when(
    rec_gender == "F" ~ "Women",
    rec_gender == "M" ~ "Men"
  ))

data_CHB_ES <- data_CHB_ES |> 
  mutate(don_gender = case_when(
    don_gender == "F" ~ "Women",
    don_gender == "M" ~ "Men"
  ))


#Renommer les valeurs de don_cod
#Anoxie = Anoxia, Traumatique A.V.P. et Traumatique Non A.V.P. = Head trauma, Vasculaire = Cerebrovascular accident or stroke,
#tous les autres = Other
data_CHB_ES <- data_CHB_ES |> 
  mutate(don_cod = case_when(
    don_cod == "Anoxie" ~ "Anoxia",
    don_cod == "Traumatique A.V.P." ~ "Head trauma",
    don_cod == "Traumatique Non A.V.P." ~ "Head trauma",
    don_cod == "Vasculaire" ~ "Cerebrovascular accident or stroke",
    TRUE ~ "Other"
  ))

#Création variable graft_surv_years en divisant graft_surv_days par 365.25
data_CHB_ES <- data_CHB_ES %>%
  mutate(graft_surv_years = graft_surv_days / 365.25)

#Nouvelle variable graft_event à partir de tfl_graft_status
# graft_event = 1 si tfl_graft_status = DCD ou ARF, graft_event = 0 si tfl_graft_status = GRF
data_CHB_ES <- data_CHB_ES %>%
  mutate(graft_event = case_when(
    tfl_graft_status_y %in% c("DCD", "ARF") ~ 1,
    tfl_graft_status_y == "GRF" ~ 0,
    TRUE ~ NA_real_
  ))

#Numérotation des biopsies

patient_data <- data_CHB_ES %>%
  select(
    tx_id, nom, prenom, rec_gender, rec_birth_dt, abo_receveur,
    rec_age_at_tx, rec_tx_dt, mult_tx, type_greffe_mutiple,
    rec_hgt_cm, rec_wgt_kg, bmi, tfl_lastupdate,
    survie_greffon_annee, survie_greffon_1_annee, survie_greffon_3_annee,
    survie_greffon_5_annee, survie_greffon_10_annee, survie_greffon_15_annee,
    survie_greffon_20_annee, survie_greffon_25_annee, survie_greffon_30_annee_27,
    age_donneur_au_prelevement, graft_cumulated_age, d_age_rec_donneur,
    age_cumule_greffon_70_aa, age_cumule_greffon_80_aa,
    age_cumule_greffon_90_aa, age_cumule_greffon_100_aa,
    cause_s_deces_receveur, etat_du_donneur, don_gender,
    don_hgt_cm, don_wgt_kg, don_cod, abo_donneur,
    recipient_age_group, don_age, donor_age_group,
    graft_surv_days, tfl_graft_status_y, graft_failure
  ) %>%
  distinct(tx_id, .keep_all = TRUE)

biopsy_data  <- data_CHB_ES %>%
  select(-nom, -prenom, -rec_gender, -rec_birth_dt, -abo_receveur,
         -rec_age_at_tx, -rec_tx_dt, -mult_tx, -type_greffe_mutiple,
         -rec_hgt_cm, -rec_wgt_kg, -bmi, -tfl_lastupdate,
         -survie_greffon_annee, -survie_greffon_1_annee, -survie_greffon_3_annee,
         -survie_greffon_5_annee, -survie_greffon_10_annee, -survie_greffon_15_annee,
         -survie_greffon_20_annee, -survie_greffon_25_annee, -survie_greffon_30_annee_27,
         -age_donneur_au_prelevement, -graft_cumulated_age, -d_age_rec_donneur,
         -age_cumule_greffon_70_aa, -age_cumule_greffon_80_aa,
         -age_cumule_greffon_90_aa, -age_cumule_greffon_100_aa,
         -cause_s_deces_receveur, -etat_du_donneur, -don_gender,
         -don_hgt_cm, -don_wgt_kg, -don_cod, -abo_donneur,
         -recipient_age_group, -don_age, -donor_age_group,
         -graft_surv_days, -tfl_graft_status_y, -graft_failure) %>%
  arrange(tx_id, biopsy_dt) %>% 
  group_by(tx_id) %>%
  mutate(biopsy_number = row_number()) %>%
  ungroup()

biopsy_wide <- biopsy_data %>%
  pivot_wider(
    id_cols = tx_id,
    names_from = biopsy_number,
    values_from = -c(tx_id, biopsy_number),
    names_glue = "{.value}_bx{biopsy_number}"
  )

data_CHB_ES <- patient_data %>%
  left_join(biopsy_wide, by = "tx_id")

#----- Sauvagarde du dataset final -----
save(data_CHB_ES, file = "data_CHB_ES.RData")

