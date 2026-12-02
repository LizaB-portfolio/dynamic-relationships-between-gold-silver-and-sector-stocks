# Gold, Silver and S&P 500 Sector Indices: Dynamic Relationships Across Market Regimes

**A financial time-series econometrics project**\
**Period:** 3 January 2012 -- 26 May 2026\
**Assets:** Gold, Silver and 11 S&P 500 sector indices\
**Tools:** Python, R, pandas, statsmodels, VAR, VECM, Johansen
cointegration test, Bai--Perron structural-break test, GIRF, GFEVD

## Project overview

This project investigates how gold and silver interact with different
segments of the US equity market and whether these relationships change
across calm, crisis and recovery periods.

Rather than treating the S&P 500 as a single market, the analysis
considers 11 sector indices separately. The central research question
is:

> Do gold and silver have stable relationships with equity sectors, or
> do the direction and strength of cross-market interactions change
> across economic regimes?

The empirical analysis uses daily market quotes from Investing.com and
TradingView. It combines exploratory data analysis, statistical testing,
structural-break analysis and multivariate time-series models.

The project was developed from the empirical part of a master's thesis
and subsequently reworked into a reproducible Python/R research
workflow.

## Key findings

-   Gold and silver are positively correlated with each other (Pearson
    correlation of approximately **0.60** across all three synchronized
    groups), while their correlations with individual equity sectors are
    considerably weaker.
-   Silver is more volatile than gold: its standard deviation of daily
    log returns is approximately **2.06%**, compared with approximately
    **1.10%** for gold in the cyclical sample.
-   Cross-market forecast-variance contributions are generally small in
    several calm/recovery periods, but increase materially during the
    COVID-19 period and, for selected sectors, during the 2022 crisis.
-   In the COVID-19 period, the combined contribution of gold and silver
    shocks to the forecast error variance of Information Technology
    reaches **11.40%**. In the defensive group, Consumer Staples shocks
    explain **14.73%** of gold's forecast error variance.
-   The relationship between the two precious metals is much stronger
    than most metal--sector relationships: across the estimated systems,
    gold shocks explain approximately **22.43--37.14%** of silver's
    forecast error variance, while silver shocks explain approximately
    **13.84--32.64%** of gold's.
-   The results do **not** establish gold or silver as universal hedges
    or safe havens. Gold is better viewed as a potential portfolio
    diversifier whose protection is regime- and sector-dependent;
    silver's higher volatility makes its defensive role less reliable.

These are reduced-form statistical results, not proof of structural
causality or a tested investment strategy.

## Research design and data

### Assets

The dataset contains 13 daily price series:

-   Precious metals: Gold and Silver.
-   S&P 500 sector indices:
    -   Consumer Discretionary
    -   Consumer Staples
    -   Energy
    -   Financials
    -   Health Care
    -   Industrials
    -   Information Technology
    -   Materials
    -   Real Estate
    -   Telecom Services
    -   Utilities

Gold and silver are quoted in US dollars per troy ounce. Sector indices
represent different parts of the US equity market.

### Sector grouping

To keep the multivariate systems interpretable and reduce
overparameterization, sector indices are assigned to three analytical
groups. This is an author-defined classification based on the economic
characteristics of the sectors and the research objective; it is not a
formal GICS classification of cyclicality.

  ------------------------------------------------------------------------
  Group                 Sector indices              Variables in the model
  --------------------- --------------------- ----------------------------
  Cyclical              Consumer              6, including Gold and Silver
                        Discretionary,        
                        Financials,           
                        Industrials,          
                        Materials             

  Defensive             Consumer Staples,     5, including Gold and Silver
                        Health Care,          
                        Utilities             

  Mixed                 Information           6, including Gold and Silver
                        Technology, Real      
                        Estate, Telecom       
                        Services, Energy      
  ------------------------------------------------------------------------

The groups are synchronized independently. Therefore, their first
observation dates and sample sizes can differ. The relevant requirement
is that all variables within a given model share the same trading dates.

### Sample periods

The full sample is divided into seven subperiods to compare
relationships under different market conditions.

  ------------------------------------------------------------------------
  Period                  Dates                    Market regime
  ----------------------- ------------------------ -----------------------
  1                       03.01.2012--31.07.2015   Calm growth

  2                       01.08.2015--31.12.2016   Chinese market and
                                                   commodity-market crisis

  3                       01.01.2017--31.12.2019   Relatively stable
                                                   pre-pandemic period

  4                       01.01.2020--31.12.2020   COVID-19 crisis

  5                       01.01.2021--22.02.2022   Post-pandemic recovery

  6                       23.02.2022--31.12.2022   2022 geopolitical and
                                                   financial-market crisis

  7                       01.01.2023--26.05.2026   Subsequent recovery
                                                   period
  ------------------------------------------------------------------------

The boundaries were primarily selected using visual analysis of price
and return dynamics and then compared with the dates identified by the
Bai--Perron procedure. The break test is a supporting diagnostic: it is
not expected to identify every economically meaningful regime boundary
or to return identical dates for every asset.

### Data sources

Daily historical quotes were downloaded from:

-   [Investing.com](https://www.investing.com/)
-   [TradingView](https://www.tradingview.com/)

The original Excel files are stored in `data_raw/`. The project uses the
archived files included in the repository; a future download from a data
provider may differ because of revisions, changes in quote availability
or differences in historical data coverage.

## Methodology

The workflow is split between Python and R.

### 1. Data preparation

`data_preparation_and_eda.py` performs the following operations:

1.  Loads the 13 Excel files.
2.  Validates the date and price columns, checks duplicate dates,
    non-numeric and non-finite values, and rejects non-positive prices.
3.  Aligns trading dates separately within each sector group and removes
    observations with missing values in that group.
4.  Calculates logarithms of prices.
5.  Calculates daily log returns as the first difference of log prices,
    multiplied by 100:

\[ r_t = 100 `\times `{=tex}(`\ln `{=tex}P_t - `\ln `{=tex}P\_{t-1}) \]

6.  Creates period-specific datasets for both log-price levels and log
    returns.
7.  Exports 42 CSV datasets: 21 return datasets and 21 log-level
    datasets.

Log-price levels are used for cointegration testing and VECM estimation.
Log returns are used for stationary time-series analysis and VAR
estimation.

### 2. Exploratory data analysis

The EDA includes:

-   Normalized price charts (initial value = 100).
-   Daily log-return charts for all assets.
-   Descriptive statistics.
-   Pearson correlation matrices.
-   HAC-based significance tests for pairwise correlations, with a Holm
    correction for multiple comparisons.

For correlation significance, the code estimates pairwise regressions
with Newey--West HAC standard errors (maximum lag = 5). The correlation
coefficient itself is Pearson's (r); HAC standard errors and the Holm
correction are used for inference, not to calculate the coefficient.

The mixed-group normalized-price chart excludes Information Technology
because its price scale obscures the other series; a separate
Information Technology price chart is saved.

#### Normalized prices

![Normalized prices --- cyclical
group](outputs/figures/normalized_prices_cyclical.png)

![Normalized prices --- defensive
group](outputs/figures/normalized_prices_defensive.png)

![Normalized prices --- mixed
group](outputs/figures/normalized_prices_mixed.png)

The normalized price charts show broad upward trends across most series,
while Energy behaves differently and fluctuates around a comparatively
different trajectory. Noticeable market-wide drawdowns and changes in
volatility appear around 2015--2016, 2020 and 2022. Consumer Staples and
Utilities generally display lower return volatility than more cyclical
sectors.

#### Descriptive statistics

The following values are taken from the full-period
descriptive-statistics tables in the thesis and correspond to the
synchronized group samples. Returns and standard deviations are
expressed in percentage points.

  -----------------------------------------------------------------------
  Asset and       Mean daily Std. deviation  Minimum daily  Maximum daily
  sample              return                        return         return
  ----------- -------------- -------------- -------------- --------------
  Gold ---           0.0320%         1.0986      −11.4991%        8.5442%
  cyclical                                                 
  group                                                    

  Silver ---         0.0276%         2.0624      −23.0158%       12.6583%
  cyclical                                                 
  group                                                    

  Consumer           0.0330%         0.9078      −11.8255%        8.0747%
  Staples ---                                              
  defensive                                                
  group                                                    

  Energy ---         0.0157%         1.7958      −22.4172%       13.2988%
  mixed group                                              
  -----------------------------------------------------------------------

Silver has the highest standard deviation among the two precious metals
and records the most severe daily loss in the displayed examples.
Consumer Staples has lower volatility than gold in the defensive sample.
This is one reason why silver should not automatically be treated as a
defensive asset and why gold's protective role should be assessed
relative to the particular sector.

The complete descriptive-statistics tables are available in the
repository:

![Descriptive statistics --- cyclical
group](outputs/figures/descriptive_stats_cyclical.png)

![Descriptive statistics --- defensive
group](outputs/figures/descriptive_stats_defensive.png)

![Descriptive statistics --- mixed
group](outputs/figures/descriptive_stats_mixed.png)

#### Correlation analysis

The following Pearson correlations were calculated from the final
prepared daily-return datasets across the seven subperiods. The
calculations use the synchronized observations within each group.

  ------------------------------------------------------------------------
  Group                     Gold--Silver Gold vs. sector  Silver
                                         indices          vs. sector
                                                          indices
  ---------------- --------------------- ---------------- ----------------
  Cyclical                         0.597 Consumer         Consumer
                                         Discretionary    Discretionary
                                         0.059;           0.100;
                                         Financials       Financials
                                         −0.022;          0.065;
                                         Industrials      Industrials
                                         0.059; Materials 0.111; Materials
                                         0.146            0.166

  Defensive                        0.598 Consumer Staples Consumer Staples
                                         0.085; Health    0.052; Health
                                         Care 0.054;      Care 0.075;
                                         Utilities 0.148  Utilities 0.095

  Mixed                            0.597 Information      Information
                                         Technology       Technology
                                         0.064; Real      0.108; Real
                                         Estate 0.125;    Estate 0.115;
                                         Telecom 0.078;   Telecom 0.099;
                                         Energy 0.077     Energy 0.112
  ------------------------------------------------------------------------

The correlation matrices indicate a consistent positive relationship
between gold and silver. By contrast, the absolute correlations between
either metal and an individual sector are below 0.23 in these
full-period samples.

This is evidence of relatively weak linear co-movement between the
metals and individual sectors, not evidence of a hedge or safe-haven
property. Correlation is a pairwise measure and does not account for the
dynamics or joint influence of other variables.

![Correlation matrix --- cyclical
group](outputs/figures/correlation_matrices/correlation_cyclical.png)

![Correlation matrix --- defensive
group](outputs/figures/correlation_matrices/correlation_defensive.png)

![Correlation matrix --- mixed
group](outputs/figures/correlation_matrices/correlation_mixed.png)

### 3. Stationarity tests and lag selection

`data_tests.py` loads and validates all 42 prepared datasets and runs:

-   Augmented Dickey--Fuller (ADF).
-   KPSS.
-   VAR lag-order selection using AIC, BIC/SIC, HQIC and FPE.

For log-price levels, the stationarity tests include a constant and
linear trend; for log returns, they include a constant. ADF uses a
maximum lag of 12 and BIC-based automatic lag selection. KPSS uses
automatic lag selection.

The tests are conducted separately for each group and subperiod.
Conflicting ADF/KPSS outcomes are retained as conflicting or
inconclusive results rather than silently treated as definitive
evidence.

The resulting tests and lag-selection tables are saved in
`outputs/econometric_tests/`.

### 4. Structural breaks: Bai--Perron

The R script `bai-perron.R` applies the Bai--Perron multiple-break
procedure to each asset's daily log returns.

Two specifications are considered:

-   `Return ~ 1` --- structural changes in the mean return.
-   `Return² ~ 1` --- structural changes in the unconditional second
    moment of returns.

The minimum segment length is 5% of the observations, the maximum number
of candidate breaks is 8, and BIC is used to select the number of
breaks. A 21-observation rolling standard deviation is shown in the
second-moment visualizations.

For most sector indices, the selected second-moment breaks cluster
around February and November 2020. These dates are consistent with
substantial changes in market volatility during the pandemic. Gold and
silver also have asset-specific break dates.

The second-moment specification is a proxy for changes in return
dispersion; it is **not** a GARCH model and does not estimate
conditional volatility. The break dates are univariate and need not
coincide across assets.

![Example of Bai--Perron second-moment
breaks](outputs/bai-perron/results/figures/second_moment_breaks/Cons_discr_second_moment_breaks.png)

Detailed dates, segment statistics and BIC tables are stored in
`outputs/bai-perron/results/tables/`.

### 5. Johansen cointegration test

`johansen.R` applies both Trace and Maximum Eigenvalue statistics to the
log-price-level datasets. The deterministic specification is Case II: a
restricted constant in the cointegration relation. The VAR order in
levels is 2, corresponding to one lagged difference in the VECM.

The test is run for all 21 group-period combinations.

The final model inventory contains three unambiguous rank-1 cointegrated
systems:

-   Cyclical group, period 7.
-   Defensive group, period 4.
-   Defensive group, period 6.

Four additional datasets have disagreement between the Trace and Maximum
Eigenvalue rank decisions: cyclical period 4, defensive period 1, and
mixed periods 4 and 7. These cases are not automatically treated as
cointegrated. The final specification uses VAR for them.

The rank results and detailed test statistics are available in
`outputs/econometric_tests/tables/johansen_case_ii_summary.csv` and
`johansen_case_ii_details.csv`.

### 6. VAR and VECM estimation

The final model set consists of:

  ------------------------------------------------------------------------
  Model                            Number of systems Specification
  --------------------- ---------------------------- ---------------------
  VAR                                             18 VAR(1) on daily log
                                                     returns, unrestricted
                                                     intercept

  VECM                                             3 Rank 1, one lagged
                                                     difference
                                                     (equivalent to VAR(2)
                                                     in levels),
                                                     restricted constant
                                                     in the cointegration
                                                     relation
  ------------------------------------------------------------------------

Lag orders and cointegration specifications were compared across
alternatives. The selected configurations reflect the combined evidence
from information criteria, Johansen rank tests and residual diagnostics.
In several cases, alternative specifications produced worse residual
diagnostics or did not provide sufficiently consistent evidence for a
VECM.

The model inventory is saved in
`outputs/R_models/tables/model_inventory.csv`.

### 7. Model diagnostics

The models are assessed using:

-   Stability/root checks.
-   Portmanteau tests for residual autocorrelation.
-   Jarque--Bera tests for residual normality.
-   ARCH-LM tests for conditional heteroskedasticity.

The final diagnostic table contains 119 univariate residual checks
across the 21 systems.

Key results:

-   All systems pass the stability assessment, with the expected unit
    roots in the cointegrated VECM systems treated as common stochastic
    trends rather than explosive transitory roots.
-   Jarque--Bera rejects residual normality in 105 of 119 checks.
-   ARCH-LM detects ARCH effects in 69 of 119 checks.
-   Residual autocorrelation is detected by at least one Portmanteau
    variant in 8 of the 21 systems.

Thus, the models are stable, but their residuals do not satisfy all
classical assumptions. The bootstrap intervals and cautious
interpretation are important; they do not eliminate the consequences of
misspecification, non-normality or heteroskedasticity.

Full diagnostics are available in
`outputs/R_models/tables/diagnostics.csv` and `roots_and_stability.csv`.

### 8. Generalized impulse responses (GIRF)

The project calculates both orthogonalized IRF (OIRF) and generalized
IRF (GIRF).

-   OIRF relies on Cholesky decomposition and depends on variable
    ordering.
-   GIRF does not depend on variable ordering and is used as the primary
    basis for interpretation.

The horizon is 20 trading days. Uncertainty is assessed with 500
circular multivariate moving-block residual bootstrap replications and
95% percentile confidence intervals. Residual vectors are resampled
jointly. All requested bootstrap replications were successful for the 21
systems.

A response is treated as statistically distinguishable from zero when
its 95% bootstrap interval excludes zero. The contemporaneous horizon (h
= 0) is not interpreted as delayed transmission; the discussion of
cross-market dynamics focuses on subsequent horizons.

#### GIRF findings by period

**Period 1 --- calm growth, 2012--2015.**\
Cross-market responses are limited. The clearest relationships are
concentrated in selected silver-sector interactions, including responses
to Materials and Energy shocks. Broad, persistent transmission between
gold and the equity sectors is not observed. The gold--silver
relationship is much more pronounced than most metal--sector
interactions.

**Period 2 --- Chinese and commodity-market crisis, 2015--2016.**\
Significant cross-market responses remain scattered and generally
short-lived. Some effects involve silver and selected sectors, including
Materials, Consumer Staples and Utilities. There is no consistent
pattern in which either metal systematically offsets or drives all
equity-sector movements.

**Period 3 --- stable pre-pandemic period, 2017--2019.**\
The number of significant cross-market responses is small. Most
metal--sector responses are statistically indistinguishable from zero,
consistent with the relatively weak full-period correlations. Isolated
responses do not establish a general relationship.

**Period 4 --- COVID-19, 2020.**\
This period shows the broadest increase in cross-market interactions.
Significant responses appear in all three groups, with several effects
involving Consumer Staples, Health Care, Utilities, Information
Technology and Real Estate. The signs and persistence differ by sector
and by the direction of the shock. The results therefore indicate
stronger interaction during the crisis, not a uniform defensive response
of gold or silver.

**Period 5 --- post-pandemic recovery, 2021--February 2022.**\
Most cross-market responses are again weak or statistically
insignificant. A few isolated interactions remain, particularly around
Energy and Consumer Staples. The results do not support a stable hedge
relationship during the recovery period.

**Period 6 --- 2022 crisis.**\
The responses are selective and sector-dependent. Interactions involving
Utilities, Health Care, Materials and Energy are more visible than in
several calm periods. Some effects persist for longer horizons in the
defensive group, while many cyclical and mixed-sector responses are
concentrated in the first few trading days. The evidence does not
support a universal safe-haven effect across sectors.

**Period 7 --- 2023--May 2026.**\
The cyclical system is estimated as a VECM and exhibits several
statistically significant responses that persist across the 20-day
horizon, particularly around Materials and Industrials. The defensive
and mixed groups mostly show isolated, short-horizon effects. This
difference should be interpreted in the context of the cointegrated
specification in the cyclical system; persistent reduced-form responses
are not proof of structural causality.

The full GIRF figures and numerical values are stored in
`outputs/R_models/figures/` and
`outputs/R_models/tables/all_irf_values.csv`.

Example: COVID-19, defensive group:

![GIRF --- period 4, defensive
group](outputs/R_models/figures/period4_d_girf.png)

Example: 2022 crisis, cyclical group:

![GIRF --- period 6, cyclical
group](outputs/R_models/figures/period6_c_girf.png)

### 9. Generalized forecast error variance decomposition (GFEVD)

The project also calculates orthogonalized FEVD (OFEVD) and generalized
FEVD (GFEVD). GFEVD is used for the main interpretation because it does
not depend on the ordering of variables. The generalized shares are
normalized to 100%.

The table below reports, at the 20-trading-day horizon, the **largest**
cross-market contribution in each direction for each group and period:

-   **Metals → sector:** the largest share of a sector's forecast error
    variance explained by either gold or silver shocks.
-   **Sector → metals:** the largest share of gold's or silver's
    forecast error variance explained by a sector shock.

These are maxima within each system, not averages across sectors.

  --------------------------------------------------------------------------------------------------
  Period   Cyclical: metals       Cyclical:    Defensive:   Defensive:  Mixed: metals  Mixed: sector
                   → sector sector → metals      metals →     sector →       → sector       → metals
                                                   sector       metals                
  -------- ---------------- --------------- ------------- ------------ -------------- --------------
  1                   1.65%           2.91%         0.65%        0.63% 2.64% (Energy)  2.41% (Energy
                (Materials)    (Materials →     (Consumer (Utilities →                     → Silver)
                                    Silver)      Staples)        Gold)                

  2                   3.38%           7.13%         3.58%        7.20%          2.72% 4.27% (Telecom
               (Financials)   (Financials →   (Utilities) (Utilities →      (Telecom)      → Silver)
                                      Gold)                    Silver)                

  3                   1.91%           3.33% 1.32% (Health        0.89% 1.05% (Energy)    1.08% (Real
               (Financials)   (Financials →         Care) (Utilities →                      Estate →
                                      Gold)                    Silver)                       Silver)

  4        10.14% (Consumer          10.04%         9.34%       14.73%         11.40%          9.04%
             Discretionary)       (Consumer     (Consumer    (Consumer   (Information   (Information
                            Discretionary →      Staples)    Staples →    Technology)   Technology →
                                      Gold)                      Gold)                       Silver)

  5                   0.87%           1.67%         0.97%        1.37% 2.03% (Energy)    1.35% (Real
               (Financials)    (Materials →     (Consumer    (Consumer                      Estate →
                                    Silver)      Staples)    Staples →                       Silver)
                                                                 Gold)                

  6                   3.73%           8.03%         3.26%        6.27% 9.98% (Energy)  5.71% (Energy
                (Materials)    (Materials →   (Utilities) (Health Care                     → Silver)
                                    Silver)                  → Silver)                

  7                   2.14%           7.54%         3.15%        2.75%    2.01% (Real          3.05%
                (Materials)    (Materials →   (Utilities) (Utilities →        Estate)   (Information
                                    Silver)                      Gold)                  Technology →
                                                                                             Silver)
  --------------------------------------------------------------------------------------------------

#### Interpretation by market regime

-   **Periods 1 and 3 --- calmer markets:** cross-market variance
    contributions are generally low. The largest contributions are
    concentrated in a small number of sectors and are not consistent
    across groups.
-   **Period 2 --- Chinese/commodity-market crisis:** some sector shocks
    explain a larger share of metal forecast variance, particularly
    Financials and Utilities. The increase is selective rather than
    broad-based.
-   **Period 4 --- COVID-19:** cross-market contributions rise
    substantially across all three groups. This is the clearest period
    of stronger interaction. For example, Consumer Staples shocks
    explain 14.73% of gold's forecast error variance, while gold and
    silver shocks jointly explain 9.34% of Consumer Staples' variance.
-   **Period 5 --- recovery:** cross-market shares fall again and are
    mostly small. This is consistent with the limited GIRF evidence for
    persistent metal--sector transmission.
-   **Period 6 --- 2022 crisis:** the largest interactions are
    sector-specific. Energy is prominent in the mixed group, Materials
    in the cyclical group, and Health Care/Utilities in the defensive
    group.
-   **Period 7 --- subsequent recovery:** most metal-to-sector shares
    remain modest, but some sector-to-metal contributions remain
    noticeable, particularly Materials-to-Silver in the cyclical system.
    The cyclical VECM also produces persistent GIRF responses, so the
    recovery period should not be described as complete independence
    between markets.

The gold--silver link is more substantial than most metal--sector links.
At the 20-day horizon, gold shocks explain approximately
**22.43--37.14%** of silver's forecast error variance across the
systems; silver shocks explain approximately **13.84--32.64%** of gold's
forecast error variance.

Selected GFEVD examples with 95% bootstrap intervals:

-   In period 4, Consumer Staples shocks explain **14.73%** of gold's
    forecast error variance (95% interval: **0.82--30.58%**).
-   In period 4, gold shocks explain **5.96%** of Information
    Technology's forecast error variance (95% interval:
    **1.18--10.21%**).
-   In period 6, gold shocks explain **2.25%** of Materials' forecast
    error variance (95% interval: **0.48--5.28%**).

The intervals can be wide, especially in shorter crisis samples. Point
estimates should therefore be considered together with their bootstrap
uncertainty.

Example: COVID-19, defensive group:

![GFEVD --- period 4, defensive
group](outputs/R_models/figures/period4_d_gfevd.png)

![GFEVD with bootstrap intervals --- period 4, defensive
group](outputs/R_models/figures/period4_d_gfevd_bootstrap.png)

Example: 2022 crisis, cyclical group:

![GFEVD --- period 6, cyclical
group](outputs/R_models/figures/period6_c_gfevd.png)

All numerical FEVD values and bootstrap intervals are stored in
`outputs/R_models/tables/all_fevd_values.csv` and
`gfevd_bootstrap_summary.csv`.

## Overall conclusions: hedge, diversifier or safe haven?

The results suggest that the relationship between precious metals and US
equity sectors is **time-varying and sector-dependent**. Calm periods
generally show weaker cross-market interactions, while crisis periods
--- particularly 2020 --- show larger forecast-variance contributions
and more numerous significant impulse responses.

However, stronger interaction during a crisis does not automatically
mean that a metal protects an equity portfolio. GFEVD measures the
contribution of shocks to forecast uncertainty; it does not show whether
the response is positive or negative. GIRF provides the direction of the
response, but the observed responses are not uniformly negative for
equity shocks or uniformly positive for metal prices.

The three investment concepts must therefore be distinguished:

-   **Hedge:** an asset that is negatively correlated with another asset
    or portfolio on average.
-   **Diversifier:** an asset with imperfect, often low, correlation
    that may improve portfolio diversification.
-   **Safe haven:** an asset that maintains an uncorrelated or negative
    relationship with the risky asset specifically during extreme market
    stress.

### Gold

Gold is a plausible **diversification candidate** for the sector
portfolios considered: its full-sample correlations with individual
sectors are relatively low, and its volatility is lower than silver's in
the descriptive statistics.

The analysis does not establish gold as a reliable universal hedge or
safe haven. Crisis-period responses vary by sector and period; some
interactions are positive, some negative or statistically
indistinguishable from zero. The evidence is more consistent with
selective, regime-dependent diversification than with a stable
protective relationship.

### Silver

Silver has a stronger industrial component and substantially higher
volatility. Its correlations with sectors remain relatively low in the
full sample, but its return distribution is much wider and its responses
vary across regimes.

The results do not support treating silver as a dependable defensive
asset. Its relationship with gold is strong, but that does not make it a
substitute for gold as a portfolio hedge.

### Final assessment

The project supports three cautious conclusions:

1.  Gold and silver are strongly related to each other compared with
    most of their relationships with individual equity sectors.
2.  Metal--sector interactions intensify in some crisis periods, but the
    direction and persistence depend on the sector and regime.
3.  Gold may be useful as a **potential diversifier**, but the current
    analysis does not prove that it consistently hedges sector losses or
    acts as a safe haven during extreme market stress. The evidence for
    silver as a defensive asset is weaker.

A definitive investment conclusion would require conditional-correlation
and tail-risk analysis, portfolio backtesting, and explicit tests of
downside protection. The current project studies dynamic statistical
relationships; it does not evaluate a live trading strategy or
demonstrate realized portfolio-risk reduction.

## Limitations and directions for further research

The findings should be interpreted in light of the following
limitations.

### Data and sample construction

-   The analysis relies on historical daily quotes downloaded from
    Investing.com and TradingView. Provider revisions, quote conventions
    and historical availability can affect exact values. The repository
    preserves the source Excel files used in this run.
-   Financial markets have different trading calendars and closing
    times. Synchronization within each group removes dates without a
    complete set of observations, but it does not eliminate all
    non-synchronous trading effects or differences in market closing
    times.
-   The three groups have different sample sizes and, in some cases,
    different first observation dates. This is intentional and should be
    considered when comparing results across groups.
-   The study uses daily observations. Intraday price discovery and the
    order of events within a trading day cannot be identified.
-   The analysis covers US sector indices and does not capture
    heterogeneity among individual companies within each sector.

### Structural breaks and period selection

-   The seven periods are selected using visual market analysis and
    economic context, with Bai--Perron results used as supporting
    evidence. The univariate break dates do not necessarily coincide
    across assets.
-   The Bai--Perron analysis of squared returns is a proxy for changes
    in the unconditional second moment, not a direct estimate of
    conditional volatility. It does not replace GARCH-type modeling.
-   Splitting the sample reduces the influence of major regime changes
    on a single model, but it also reduces the number of observations in
    each system. Some crisis-period samples contain only around 190--281
    observations.
-   A fixed VAR/VECM is estimated within each subperiod. Structural
    changes that occur inside a subperiod may still affect the
    estimates.

### Econometric specification and inference

-   Johansen rank decisions are not unanimous in four group-period
    datasets. VAR is retained in these cases rather than imposing a
    cointegrating relationship without consistent evidence.
-   Alternative lag orders, ranks, deterministic specifications and
    VAR/VECM choices were examined. The selected specifications
    performed better among the alternatives tested, but they do not
    remove all diagnostic problems.
-   Residual normality is rejected in most univariate checks, ARCH
    effects are present in many equations, and residual autocorrelation
    remains in several systems. These issues can affect the precision of
    impulse-response and variance-decomposition inference.
-   Bootstrap confidence intervals improve inference under non-normal
    residuals, but they do not correct omitted variables, structural
    misspecification, residual dependence or time-varying volatility.
-   GIRF and GFEVD are based on reduced-form models. They are not
    structural causal effects. OIRF/FEVD results are also calculated for
    comparison, but orthogonalized responses depend on variable
    ordering.
-   The model includes only the two metals and sector indices. It does
    not explicitly control for common macroeconomic drivers such as the
    US dollar, real interest rates, inflation expectations, monetary
    policy, oil prices, volatility indices or geopolitical risk.

### Investment interpretation

-   Low correlation alone does not demonstrate that a metal improves a
    portfolio or protects it during a crash.
-   A hedge, a diversifier and a safe haven are different concepts.
    Safe-haven properties require explicit evidence during extreme
    downside market conditions.
-   No portfolio optimization, rebalancing strategy, transaction costs,
    dividends, risk-adjusted performance, maximum drawdown, VaR or CVaR
    analysis is included.
-   The results are historical and should not be interpreted as
    investment advice or as a guarantee of future relationships.

### Possible extensions

Further research could strengthen the investment interpretation by:

1.  Adding macroeconomic and financial controls, such as the US dollar
    index, real Treasury yields, inflation expectations, monetary-policy
    rates, oil prices and market-volatility indicators.
2.  Estimating DCC-GARCH or other multivariate volatility models to
    capture time-varying conditional correlations and volatility
    clustering.
3.  Applying quantile methods, copulas or tail-dependence measures to
    test hedge and safe-haven properties specifically during extreme
    market losses.
4.  Testing common structural breaks and regime-switching specifications
    rather than relying only on separate univariate break dates and
    fixed subperiod models.
5.  Conducting portfolio backtests with rebalancing, transaction costs
    and risk metrics such as volatility, Sharpe ratio, maximum drawdown,
    VaR and CVaR.
6.  Performing additional robustness checks across data providers,
    sample boundaries, frequencies and model specifications.

## Repository structure

``` text
.
├── data_raw/
│   └── 13 source Excel files
│
├── outputs/
│   ├── data_for_models/
│   │   └── 42 CSV datasets: log levels and daily log returns
│   │
│   ├── figures/
│   │   ├── normalized price charts
│   │   ├── descriptive statistics
│   │   └── correlation matrices
│   │
│   ├── econometric_tests/
│   │   └── ADF, KPSS, lag-selection and Johansen results
│   │
│   ├── bai-perron/
│   │   └── structural-break tables and figures
│   │
│   └── R_models/
│       ├── figures/
│       ├── tables/
│       └── model_objects/
│
├── data_preparation_and_eda.py
├── data_tests.py
├── bai-perron.R
├── johansen.R
├── models_estimation_evaluation_and_results_interpretation.R
├── requirements.txt
├── renv.lock
└── Sector Stocks.Rproj
```

## Reproducing the analysis

Run the scripts from the repository root.

### Python

``` bash
python -m venv .venv
```

Activate the environment and install dependencies:

``` bash
pip install -r requirements.txt
```

Run the data preparation and EDA script:

``` bash
python data_preparation_and_eda.py
```

Run the statistical tests and lag selection:

``` bash
python data_tests.py
```

### R

Open `Sector Stocks.Rproj` in RStudio and restore the package
environment:

``` r
renv::restore()
```

Run the R scripts in the following order:

``` r
source("bai-perron.R")
source("johansen.R")
source("models_estimation_evaluation_and_results_interpretation.R")
```

The scripts read the prepared CSV files from `outputs/data_for_models/`
and save tables, figures and model objects in `outputs/`.

## Technologies

**Python** - pandas - NumPy - SciPy - statsmodels - Matplotlib

**R** - urca - vars - tsDyn - strucchange - ggplot2 - readr - dplyr -
zoo

## Author and project context

This repository is an independent portfolio version of the empirical
research conducted for a master's thesis in Economics at Voronezh State
University.

The project demonstrates practical work with financial time-series data,
data validation and transformation, exploratory analysis, statistical
inference, structural-break detection, cointegration testing,
multivariate time-series modeling, residual diagnostics, bootstrap
inference and interpretation of dynamic relationships.

**The objective is to make the analytical workflow, model choices,
empirical findings and limitations transparent and reproducible.**
