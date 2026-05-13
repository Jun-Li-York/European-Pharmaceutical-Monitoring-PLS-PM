library(seminr)
library(ggplot2)
library(writexl)

Combined_removed <- Combined_imputed_data[,-c(18,67,68,69)]
Combined_removed <- na.omit(Combined_removed)


#model construction
#full model
pharm_mm <- constructs(
  composite("PharmProperty", 
            c("LogKow", "MW", "MV", "NR", "NRB", "UI",
              "LogD7.4", "Half-Life_1", "Half-Life_2",
              "TWR", "FDEU", "BasicpKa",  "AcidicpKa", "Class_1",
              "pH_1_structure_+1", "pH_1_structure_Neutral", "pH_1_structure_-1", "pH_1_structure_+1-1_Zwitterionic",
              "pH_2_structure_+1", "pH_2_structure_Neutral", "pH_2_structure_-1",
              "pH_3_structure_+1", "pH_3_structure_Neutral", "pH_3_structure_-1"), 
            weights = mode_B),
  composite("Environ", 
            c("FOREGS_sedimentTOCp_closest", "flowCEMS_m3s_sumUpstream", "flowCEMS_m3s_atSite", 
              "flowCEMS_m3s_maxUpstream", "Average Predicted sediment LogKd",
              "Season",
              "Temp_1", "Temp_2", "Temp_3", "Temp_4",
              "Prec_1", "Prec_2", "Prec_3", "Prec_4", "Prec_5",
              "pH_1", "pH_2", "pH_3",
              "EC_1", "EC_2", "EC_3",
              "DOC_1", "DOC_2", "DOC_3",
              "Flow_1", "Flow_2", "Flow_3"), 
            weights = mode_B),
  composite("Socio", 
            c("Max Usage Per Capita (g, 2022 and 2023)", "Mean Usage Per Capita (g, 2022 and 2023)",
              "Population", "GDP", "Manufacturer number", "Population density",
              "Hydrowaste_1", "Hydrowaste_2", "Hydrowaste_3", "Hydrowaste_4", "Hydrowaste_5",
              "Hydrowaste_6", "Hydrowaste_7", "Hydrowaste_8", "Hydrowaste_9", "Hydrowaste_10", 
              "Hydrowaste_11",
              "Footprint_1", "Footprint_2", "Footprint_3", "Footprint_4", "Footprint_5",
              "Area upstream", "Education", "Poverty", "Land use with heavy environmnetal impact",
              "Tourist", "Water and waste treatment", "Available beds",
              "LAT", "LON"), 
            weights = mode_B),
  composite("PharmConcentration", single_item("Concentration"), weights = mode_A)
)


#final model
pharm_mm <- constructs(
  composite("PharmProperty", 
            c("MW", "NRB", "UI",
              "Mean Usage Per Capita (g, 2022 and 2023)",
              "FDEU", "TWR",
              "pH_1_structure_Neutral"), 
            weights = mode_B),
  composite("Environ", 
            c("flowCEMS_m3s_atSite", 
              "Temp_1",
              "Prec_1",
              "pH_1",
              "EC_1",
              "DOC_1",
              "LAT", "LON"), 
            weights = mode_B),
  composite("Socio", 
            c("Population",
              "Hydrowaste_7",
              "Footprint_1",
              "Poverty",
              "Available beds"), 
            weights = mode_B),
  composite("PharmConcentration", single_item("Concentration"), weights = mode_A)
)


pharm_sm <- relationships(
  paths(from = c("PharmProperty", "Environ", "Socio"), to = "PharmConcentration"))



pls_model <- estimate_pls(data = Combined_removed,
                          measurement_model = pharm_mm,
                          structural_model  = pharm_sm,
                          inner_weights = path_weighting)

summary_pls <- summary(pls_model)
boot_pharm <- bootstrap_model(seminr_model = pls_model,
                              nboot = 999,
                              cores = NULL,
                              seed = 123)

#plot
plot(boot_pharm, title = "Bootstrapped Model")


##############################################
# Model metrics

summary_pls$paths
summary_pls$fSquare
summary_pls$it_criteria
summary_pls$iterations

summary_pls$loadings
summary_pls$loadings^2
summary_pls$reliability
summary_pls$validity$htmt


#Indicator collinearity
vif_table <- stack(summary_pls$validity$vif_items)
vif_table$MV <- rownames(vif_table)

write_xlsx(list(VIF_Items = vif_table),
           "PLSPM_VIF_Items.xlsx")


#Weight
weights_boot <- sum_boot_pharm$bootstrapped_weights
weights_boot <- as.data.frame(weights_boot)
weights_boot$Indicator <- rownames(weights_boot)

write_xlsx(weights_boot, path = "bootstrapped_outer_weights.xlsx")

