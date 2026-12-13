# ECO346 – Assignment 2 (Fall 2026)

**Registration number:** FA24-BED-026 | **Section:** B
**Focus country:** Uruguay | **Others:** West Bank and Gaza, Bulgaria, United Kingdom, Viet Nam, plus Pakistan
**Language:** Python 3 (`code/analysis.py` reads the data from the course repository and saves all figures to `figures/`)

## Repository structure

```
ECO346-A2-FA24-BED-026/
├── README.md
├── code/
│   └── analysis.py
└── figures/
    ├── fig1_slopegraph.svg
    ├── fig2a_heatmap.svg
    ├── fig2b_profiles.svg
    ├── fig3_uruguay_four_views.svg
    ├── fig4a_trajectories.svg
    ├── fig4b_event_time.svg
    └── fig4c_sigma.svg
```

---

## Question 1 – Ranking the world three ways

Figure 1: `figures/fig1_slopegraph.svg`

![Figure 1](figures/fig1_slopegraph.svg)

**World ranks of Uruguay (out of 137): I1 = 34, I2 = 34, I3 = 29**

Changing the indicators (I1 → I3) moved my countries' ranks far more than changing the formula (I1 → I2): on average 7.7 places against 1.2. The first five indicators are strongly correlated (about 0.7 to 0.9), so a country weak on one is usually weak on the others, and the geometric mean, which only punishes uneven profiles, barely changes the order. Women's labour force participation is almost uncorrelated with them, so adding it brings new information: West Bank and Gaza falls from 98 to 110, Pakistan from 116 to 128, and Viet Nam rises from 87 to 75. Caveat: a league table shows order, not distance, and it depends on the chosen goalposts and indicators, so a rank gap is not a gap in well-being.

## Question 2 – How the indicators move together

Figure 2a: `figures/fig2a_heatmap.svg`

![Figure 2a](figures/fig2a_heatmap.svg)

Figure 2b (small multiples): `figures/fig2b_profiles.svg`

![Figure 2b](figures/fig2b_profiles.svg)

**Least correlated indicator: women's labour force participation (`lfp_female`)**

(i) Women's labour force participation is least correlated: its rank correlations with the other seven lie between −0.07 and 0.13, while the other seven form a block of 0.5 to 0.9. An index that includes it no longer measures one "development" dimension, so it changes rankings for different reasons and should be justified or reported separately. (ii) Viet Nam departs from the pattern: its income, life expectancy and internet scores are 0.75 to 0.84, but tertiary enrolment is only 0.38, below the world median, although tertiary is strongly tied to income (ρ = 0.76). (iii) I chose small multiples: they make each country's own shape easy to read against a world-median tick, but make precise cross-country comparison harder, since the eye must jump between panels.

## Question 3 – One country, four views (Uruguay)

Figure 3: `figures/fig3_uruguay_four_views.svg`

![Figure 3](figures/fig3_uruguay_four_views.svg)

**Base year: 1950**
**Average annual growth rate of GDP per capita, 1950–2022: 1.47 %**

(i) Panel (b), the log axis, is truer for growth because equal vertical distances mean equal percentage changes, so the slope is the growth rate. On the linear axis (a) the rise after 2003 looks dramatic only because the level is higher. (ii) I chose 1950, the first year, so the index reads as cumulative growth (about 288 in 2022) and links to the doubling year in Question 4. Another base changes the story: the 1954 peak gives 244 in 2022, the 2002 crisis trough gives 177. (iii) The centered moving average cannot be computed for 2021 and 2022, and its last value (2020) is pulled down by the 2020 dip. The HP trend uses all data to the end, so it keeps rising smoothly (about 0.8 % a year over 2018–2022) and treats the dip as a cycle, though with no future data it is least reliable at the end.

## Question 4 – Your countries among the world's trajectories

Figure 4a: `figures/fig4a_trajectories.svg`

![Figure 4a](figures/fig4a_trajectories.svg)

Figure 4b: `figures/fig4b_event_time.svg`

![Figure 4b](figures/fig4b_event_time.svg)

Figure 4c: `figures/fig4c_sigma.svg`

![Figure 4c](figures/fig4c_sigma.svg)

**Doubling year of Uruguay: 2008**
**Standard deviation of log GDP per capita across the six countries: 1.00 (1950) and 0.84 (2022)**

(i) My six countries converged mildly: the standard deviation of log GDP per capita fell from 1.00 to 0.84, after rising to 1.10 in 1975, as Bulgaria, Viet Nam and Pakistan outgrew the UK and Uruguay. The world diverged, from 0.94 to 1.27. (ii) Figure 4b aligns everyone at the same milestone, so it shows speed: Viet Nam reaches about 340 twenty-five years after doubling, the UK about 154, and Uruguay only about 136 after 14 years. Figure 4a hides this because doubling years differ (1963 to 2008). (iii) Six hand-picked countries are not a sample of the world: the result depends on who is in the group (Uruguay's slow and Viet Nam's fast growth do much of the work), so it says little about convergence in general.

---
