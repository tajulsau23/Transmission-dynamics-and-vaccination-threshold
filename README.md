# Transmission-dynamics-and-vaccination-threshold
Transmission dynamics and vaccination threshold of hemorrhagic septicemia in water buffalo: an SEIR model of an outbreak in Bhola, Bangladesh



1. Data preparation

Extract the line list of 51 cases and 19 deaths;
Restrict the analysis to the 63 young animals;
Build the 17 daily onset counts;
Set day 0 as 17 March and fix the initial state;
Fix the latent period, infectious period and case fatality;
Define the SEIRD equations

2. Parameter estimation

Solve the SEIRD equations by Runge–Kutta;
Convert the solution into expected daily onsets;
Maximise the Poisson likelihood for the transmission rate;
Convert the transmission rate into R₀;
Estimate overdispersion and widen the confidence interval;
Check the fit against prediction intervals and residuals

3. Model comparison

Fit five competing transmission models;
Compare AIC and AICc;
Estimate early outbreak transmission;
Predict future cases;
Calculate confidence limits;
Report epidemiological findings

4. Sensitivity analysis

Set a grid of plausible latent and infectious periods;
Refit the transmission rate at every combination;
Record R₀ and the log-likelihood for each;
Map the full range of R₀ across the grid;
Identify which assumption drives the variation;
Confirm the conclusion holds everywhere on the grid

5. Vaccination analysis

Compute the critical coverage from R₀;
Carry the R₀ confidence limits into the threshold;
Re-run the model at each coverage level;
Record expected cases and the effective reproduction number;
Adjust the required coverage for imperfect vaccine efficacy;
Translate the threshold into a number of animals

6. Visualization

Plot the fitted curve against the observed onsets;
Plot the residuals and prediction intervals;
Draw the phase plane;
Draw the sensitivity surface;
Draw the profile likelihood;
Export every figure at publication resolution

7. Stochastic simulation

Rebuild the model as a chain-binomial process;
Draw the transmission rate from its confidence distribution;
Simulate 500 introductions without vaccination;
Classify major outbreaks and summarise size, deaths and timing;
Repeat the simulations at each vaccination coverage;
Repeat with the transmission rate fixed to isolate chance from uncertainty
