setwd("~/luan/Epimutation_CpG/human/Script/Analysis")
source("../Function/meth_unmeth_scatter.R")

#patient1----
dataset_combo_patient1 <- get_dataset(patient1)
dataset_patient1 <- dataset[[1]]
id_chosen_patient1 <- dataset[[2]]
names_cloneid <- names(table(patient1$EPIClone[id_chosen_patient1]))
cloneid_factor <- factor(patient1$EPIClone[id_chosen_patient1], names_cloneid)

x_var <- "meth"
y_var <- "unmeth"
directory <- "../../Output/Figures/"
patient_name <- "patient1"

directory <-  paste0(directory, patient_name)

if (!dir.exists(directory)) {
  dir.create(directory, recursive = TRUE)
}

CpG_list_patient1 <- rownames(dataset_patient1)

scatter_meth_clone(CpG_list_patient1, dataset_patient1)
  
#patient2----

dataset_combo_patient2 <- get_dataset(patient2)
dataset_patient2 <- dataset[[1]]
id_chosen_patient2 <- dataset[[2]]
names_cloneid <- names(table(patient2$EPIClone[id_chosen_patient2]))
cloneid_factor <- factor(patient2$EPIClone[id_chosen_patient2], names_cloneid)

x_var <- "meth"
y_var <- "unmeth"
directory <- "../../Output/Figures/"
patient_name <- "patient2"

directory <-  paste0(directory, patient_name)

if (!dir.exists(directory)) {
  dir.create(directory, recursive = TRUE)
}

CpG_list_patient2 <- rownames(dataset_patient2)

scatter_meth_clone(CpG_list_patient2, dataset_patient2)
