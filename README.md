# A time-varying BVAR for the euro area

This project studies how the euro-area economy responds to four kinds of shock, and how those responses have changed between 2004 and 2026. The shocks are demand, energy supply, monetary policy and financial stress. One question of special interest is how much of a change in market interest rates reaches the rates that firms pay on their bank loans, and whether it depends on the shock behind it.

The model is a Bayesian VAR estimated on monthly data for six variables: industrial production, core consumer prices, the price of oil, the one-year government bond yield, the lending rate to firms and an index of financial stress. Its coefficients, volatilities and correlations are allowed to change every month. An optional correction keeps the extreme observations of the pandemic from distorting the estimates.

## How the shocks are identified

Each shock is defined by the direction in which it moves some variables. A monetary tightening, for example, raises the one-year yield, later raises the lending rate and lowers production, and has no effect on production or core prices in the month in which it happens. These conditions must hold in every month of the sample. They are written one by one in restrictions.m, the only file that needs to be edited to change them. The response of core prices to monetary policy after the first month is deliberately left free, so that the data decide it.

## How it is estimated

The model builds on the work of Arias, Rubio-Ramírez, Shin and Waggoner on time-varying VARs identified with sign restrictions. Few random draws satisfy the conditions for four shocks at once, so discarding the ones that fail is expensive. The coefficients, the volatilities and the matrices that separate the shocks are instead drawn with elliptical slice sampling, which starts from a draw that already satisfies the conditions and moves from there to another one that does too.

## Data

The data are not included in the repository. The code reads them from an Excel file called data_ea.xlsx in a folder called data, from a sheet named Mensual with one row per month, a column called date and one column per series, as published and without transformations.

The columns used are IP, industrial production excluding construction (Eurostat, sts_inpr_m); HICP_core, consumer prices excluding energy and food (ECB, HICP.M.U2.Y.XEF000.4F0.INX); Brent, the spot price of oil (FRED, MCOILBRENTEU); Y1_AAA, the one-year yield of the AAA euro-area curve (Eurostat, irt_euryld_m); Lending_rate_NFC, the cost of new loans to firms (ECB, MIR.M.U2.B.A2I.AM.R.A.2240.EUR.N); and CISS, the monthly average of the daily indicator of systemic stress (ECB, CISS.D.U2.Z0Z.4F.EC.SS_CIN.IDX).

## How to use it

Open main.m in MATLAB and run it. That file controls everything: the variables and the sample, the prior, the pandemic correction, the length of the chains, and which checks and figures to produce. With the default settings it runs six chains in parallel and takes several hours, so it is best to start with far fewer draws. The chains are saved in the results folder and the figures in the figures folder. Each run replaces the previous one, and neither folder is included in the repository because of its size.

The code was written with MATLAB R2024b and needs the Statistics and Machine Learning Toolbox and the Parallel Computing Toolbox. It produces impulse responses for chosen dates and over time, the historical decomposition of each variable, the estimated volatilities and a set of convergence checks.

## Current state

This is work in progress. The specification is still being decided and the chains have not fully converged, so the results should not be taken as final.

## Sources

The method follows "Inference Based on Time-Varying SVARs Identified with Sign Restrictions", by Arias, Rubio-Ramírez, Shin and Waggoner, and the work on large SVARs in arXiv 2505.23542. Elliptical slice sampling is due to Murray, Adams and MacKay (2010), the treatment of correlations to Archakov and Hansen (2021), and the pandemic correction to Lenza and Primiceri (2022).
