# Clinical Data exploration

setwd("~/Desktop/current_semester/Bioinformatics/project")

path = "data/clinical_luad.txt"
clinical_data <- read.table(path, header = T, sep = "\t", check.names = F, quote = "")


summary(clinical_data)
colnames(clinical_data)
dim(clinical_data)

# "age_at_diagnosis"
# "cigarettes_per_day" 
# "years_smoked" 
# "gender" 

females <- clinical_data[clinical_data$gender == "female", ]
dim(females)
# 343 females

males <- clinical_data[clinical_data$gender == "male", ]
dim(males)
# 305

gender <- ifelse(clinical_data$gender == "female", "female", "male")

## Number of males and females
barplot(table(gender), 
        col = c("orange", "steelblue"), 
        main = "Number of females and males", 
        xlab = "Gender", 
        ylab = "Count")

## average ages
avg_female_ages <- mean(females$age_at_index, na.rm = T)
avg_male_ages <- mean(males$age_at_index, na.rm = T)

barplot(c(avg_female_ages, avg_male_ages), 
        col = c("orange", "steelblue"), 
        main = "Average ages", 
        xlab = "Gender", 
        ylab = "Years")

## mean cigarettes per-day
female_mean_cigar_per_day <- mean(females$cigarettes_per_day, na.rm = T)
male_mean_cigar_per_day <- mean(males$cigarettes_per_day, na.rm = T)

barplot(c(female_mean_cigar_per_day, male_mean_cigar_per_day), 
        col = c("orange", "steelblue"), 
        main = "Average cigarettes per-day", 
        xlab = "Gender", 
        ylab = "Number of cigarettes")

## mean years smoked
female_avg_years_smoked <- mean(females$years_smoked, na.rm = T)
male_avg_years_smoked <- mean(males$years_smoked, na.rm = T)

barplot(c(female_avg_years_smoked, male_avg_years_smoked), 
        col = c("orange", "steelblue"), 
        main = "Average years smoked", 
        xlab = "Gender", 
        ylab = "Years")




