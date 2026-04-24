# Read in data
set.seed(23)
ObsData <- read.csv('../Final Project/DATA890FinalProj.csv')
n <- nrow(ObsData)

# Only need W variables, treatment, and outcome
keepVars <- grep('^W_', names(ObsData), value = TRUE)
keepVars <- c(keepVars, 'A_SMI', 'Y_violentarrestFUto2yr')
ObsData <- subset(ObsData, select=keepVars)

################################################ 
# Inspect/clean data

# How often are variables missing?
sapply(ObsData, \(x) 100*round(mean(is.na(x)), 3))

# Drop the two variables that are missing in half of cases
ObsData <- subset(ObsData, select = -c(W_dose_1yr, W_dose_2yr))

# Variable types
sapply(ObsData, \(x) class(x))

# Look at histogram for all numeric variables
numVars <- names(ObsData)[sapply(ObsData, is.numeric)]
for(var in numVars) {
  hist(ObsData[[var]], main=var)
}

# We have some non-normality here and likely some multicollinearity
# Tackle the non-normality first to help out our future GLMs
ObsData$W_Dem_Age1.2_sqrt <- sqrt(ObsData$W_Dem_Age1.2)
ObsData$W_Num_Adult_Prior_Conv_log <- log1p(ObsData$W_Num_Adult_Prior_Conv)
ObsData$W_DERSTotal_sqrt <- sqrt(ObsData$W_DERSTotal)
ObsData$W_NASTotal_sqrt <- sqrt(ObsData$W_NASTotal)
ObsData$W_IdentityTotal_log <- log1p(ObsData$W_IdentityTotal)

# Drop old variables. The new ones will work just as well as the old ones
# for tree-based models, and should be better for GLMs
ObsData <- subset(ObsData, 
                  select = -c(W_Dem_Age1.2, W_Num_Adult_Prior_Conv, W_DERSTotal, 
                              W_NASTotal, W_IdentityTotal))

# Look at new histograms (looks good enough to me)
numVars <- names(ObsData)[sapply(ObsData, is.numeric)]
for(var in numVars) {
  hist(ObsData[[var]], main=var)
}

# Go ahead and convert A_SMI to 0 for 'No' and 1 for 'Yes' to save us trouble later
ObsData$A_SMI <- ifelse(ObsData$A_SMI=='Yes', 1, 0)

# Look at value counts for all categorical variables
catVars <- names(ObsData)[sapply(ObsData, is.character)]
for(var in catVars) {
  print(var)
  print(table(ObsData[[var]], useNA = 'ifany'))
}

# The categorical features are only rarely missing, with at most 8 cases. That's not really
# enough to create a new "missing value" level. Instead, we'll do multiple imputation, treating
# all of the categorical variables with missing values as unordered factors (or binary).
# We'll also use multiple imputation for missing continuous features. The defaults for `mice`
# are good enough for our purposes.
library(mice)

# Convert categorical variables to unordered factors
for(var in catVars) {
  ObsData[[var]] <- as.factor(ObsData[[var]])
}

# Only impute using W_ variables (don't want to use our treatment or target)
W <- subset(ObsData, select = -c(A_SMI, Y_violentarrestFUto2yr))
imp <- mice(W, m = 1)

# Get the complete version of the data
CompData <- complete(imp)

# Add in our treatment and outcome (row order is preserved)
CompData$A_SMI <- ObsData$A_SMI
CompData$Y_violentarrestFUto2yr <- ObsData$Y_violentarrestFUto2yr

# Sanity check
# Great. Nothing is missing.
sapply(CompData, \(x) 100*round(mean(is.na(x)), 3))

# Save over ObsData
ObsData <- CompData

################################################
# Step 1: Implement G-comp substitution estimator

# Set up SuperLearner
library(SuperLearner)
SL.library<- c("SL.glm", "SL.biglasso", "SL.mean", "SL.randomForest")

# Set up input data
ObsData$A <- ObsData$A_SMI
ObsData$Y <- ObsData$Y_violentarrestFUto2yr
ObsData <- subset(ObsData, select = -c(A_SMI, Y_violentarrestFUto2yr))

X <- subset(ObsData, select = -Y)
X1 <- X; X1$A <- 1
X0 <- X; X0$A <- 0

# Train outcome model with super learner
QbarSL<- SuperLearner(Y=ObsData$Y, X=X, SL.library=SL.library, family="binomial")

# Look at coefficients
QbarSL$coef

# Get predicted outcome probabilities
QbarAW <- predict(QbarSL, newdata=ObsData)$pred

# Get predicted outcome probabilities for A=0 or 1
Qbar1W <- predict(QbarSL, newdata=X1)$pred
Qbar0W <- predict(QbarSL, newdata=X0)$pred

# Get G-comp estimate with simple substitution estimator
Psihat.SS <- mean(Qbar1W - Qbar0W)
Psihat.SS

################################################
# Step 2: Implement IPTW

# Train treatment model with super learner
gHatSL <- SuperLearner(Y=ObsData$A, X=subset(ObsData, select= -c(A,Y)),
                       SL.library=SL.library, family="binomial")
gHat1W <- gHatSL$SL.predict
gHat0W <- 1 - gHat1W
summary(gHat1W) # The minimum isn't too crazy, so we shouldn't end up with insane weights
qplot(gHat1W, xlab = 'Treatment Propensities', ylab= 'Count', main = 'Propensity Score Distribution')

# Assign appropriate weights
gHatAW <- rep(NA, n)
gHatAW[ObsData$A==1] <- gHat1W[ObsData$A==1]
gHatAW[ObsData$A==0] <- gHat0W[ObsData$A==0]

# Calculate clever covariate
H.AW<- as.numeric(ObsData$A==1)/gHat1W - as.numeric(ObsData$A==0)/gHat0W
H.1W <- 1/gHat1W
H.0W <- -1/gHat0W

# Get IPTW estimate
Psihat.IPTW <- mean(H.AW*ObsData$Y)

Psihat.IPTW

################################################
# Step 3: Implement TMLE

# Get an estimate ONLY for the coefficient for H.AW
logitUpdate<- glm(ObsData$Y ~ -1 + offset(qlogis(QbarAW)) + H.AW, family='binomial')
epsilon <- logitUpdate$coefficients

# Update our estimates of Qbar
QbarAW.star <- plogis(qlogis(QbarAW) + epsilon*H.AW)
Qbar1W.star <- plogis(qlogis(Qbar1W) + epsilon*H.1W)
Qbar0W.star <- plogis(qlogis(Qbar0W) + epsilon*H.0W)

# Get estimate via TMLE
Psihat.TMLE <- mean(Qbar1W.star - Qbar0W.star)
Psihat.TMLE

################################################
# Step 4: Calculate variance for TMLE
# She has a much more concise version of this
IC <- ((ObsData$A==1)/gHat1W - (ObsData$A==0)/gHat0W) * 
  (ObsData$Y - QbarAW.star) + Qbar1W.star - Qbar0W.star - Psihat.TMLE

# Variance
IC.var <- var(IC)/n

# St.dev
IC.sd <- sqrt(IC.var)

# CI
ci.lower <- Psihat.TMLE - 1.96*IC.sd
ci.upper <- Psihat.TMLE + 1.96*IC.sd

# P-value
pval <- 2*pnorm(abs(Psihat.TMLE/IC.sd), lower.tail=F)

################################################
# Unadjusted

unadj0 <- mean(ObsData[ObsData$A==0, ]$Y)
unadj1 <- mean(ObsData[ObsData$A==1, ]$Y)
Psihat.Unadj <- unadj1 - unadj0

Psihat.Unadj

################################################
# Summary

sprintf("Simple Sub: %.4f", Psihat.SS)
sprintf("IPW       : %.4f", Psihat.IPTW)
sprintf("TMLE      : %.4f (%.4f, %.4f)", Psihat.TMLE, ci.lower, ci.upper)
sprintf("Unadjusted: %.4f", Psihat.Unadj)

