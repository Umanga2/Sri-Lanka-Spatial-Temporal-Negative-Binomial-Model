# Sri Lanka outbreak models

This specification follows [`nbinomial_SL.R`](https://github.com/geoepi/Sri-Lanka-Spatial-Temporal-Negative-Binomial-Model/blob/74b06b02976bd48884260128e9d1bded7f68867f/nbinomial_SL.R) as described in manuscript. The [final Type III formulation](#final-type-iii-model-with-famd-covariates) section describes the complete model.

## Observations, exposure, and relative risk

| Symbol | R code | Meaning |
| --- | --- | --- |
| $i$ | `id`, `ID`, or `ID.x`, depending on the formula | District index, aligned with the district adjacency graph for spatial terms |
| $t$ | `id_year`, `id_year1`, `id_year2`, `id_year3` | Year index computed as `year - min(year) + 1` |
| $Y_{it}$ | `OB` | Reported outbreak count for district $i$ and year $t$ |
| $L_{it}$ | `TotalL` | Livestock population on the input row |
| $E_{it}$ | `expected_cases`, passed as `E` | Expected outbreaks at the pooled livestock-based rate |
| $F_{it}$ | `Farm.N` or `farms_cattle` | Farm count used in the additional log offset, as specified for each fit below |
| $\mathrm{Dim}_{j,i}$ | `Dim_1` through `Dim_5` | FAMD score for dimension $j$ in district $i$, carried across years |
| $\alpha$ | `intercept` or formula term `1` | Overall intercept |
| $\theta_{it}$ | Model-based counterpart of `OB / expected_cases` | Relative risk on the livestock-based observed-to-expected scale |
| $\kappa$ | Negative-binomial size | Dispersion parameter, with $\kappa>0$. The manuscript also writes this as $k$. |

$$
\bar r=\frac{\sum_{(j,s)\in\mathcal D}Y_{js}}{\sum_{(j,s)\in\mathcal D}L_{js}},
\qquad
E_{it}=L_{it}\bar r,
$$

where $\mathcal D$ is the set of input rows. The spatial-only fits also use these rows and exposures. The district effect is shared across a district's rows in those fits.

For the Poisson and negative-binomial models, the observed-to-expected ratio is $Y_{it}/E_{it}$ and its model-based counterpart is $\theta_{it}$. The conditional count mean is $E_{it}\theta_{it}$. If $\eta_{it}$ is the sum of fitted fixed and random effects, then

$$
\log(\theta_{it})=\log(F_{it})+\eta_{it},
\qquad
E_{it}\theta_{it}=E_{it}F_{it}\exp(\eta_{it}).
$$

The livestock population enters through $E_{it}$, which R-INLA receives as `E`. The farm count enters through $\log(F_{it})$, which R-INLA receives as `offset`. Thus the log count mean includes both $\log(E_{it})$ and $\log(F_{it})$, each with coefficient one. The farm factor is included in the relative risk $\theta_{it}$. In the zero-inflated model, $E_{it}\theta_{it}$ is the Poisson component mean and $(1-\pi)E_{it}\theta_{it}$ is the mixture mean. See the [R-INLA negative-binomial likelihood documentation](https://inla.r-inla-download.org/r-inla.org/doc/likelihood/nbinomial.pdf).

## Spatial-only likelihood comparison

The three `RR01` fits use $F_{it}=\texttt{Farm.N}_{it}$ and share

$$
\log(\theta_{it})=\log(F_{it})+\alpha+b_i .
$$

The district effect $b_i$ has the BYM2 form

$$
b_i=\frac{\sqrt{\phi}\,\nu_i+\sqrt{1-\phi}\,\upsilon_i}{\sqrt{\tau_b}},
\qquad
\upsilon_i\overset{\mathrm{iid}}{\sim}\mathcal N(0,1).
$$

Here $\nu_i$ is the structured spatial component on the `SL_adj` polygon-neighbor graph, and $\upsilon_i$ is the unstructured **district** component, independent of $\nu_i$. Their subscripts identify the level of variation. The graph structure comes from the Besag precision matrix, based on the graph Laplacian $D-W$ for neighbor matrix $W$ and diagonal neighbor counts $D$. In the `RR01` fits the script explicitly enables scaling and constraints for BYM2. In the space–time fits the BYM2 calls leave those settings to R-INLA, so the equation uses $\nu_i$ with the scaling and constraints applicable to each call. See the [BYM2 documentation](https://inla.r-inla-download.org/r-inla.org/doc/latent/bym2.pdf).

| R fit | Conditional observation model |
| --- | --- |
| `RR01.poi` | $Y_{it}\sim\mathrm{Poisson}(E_{it}\theta_{it})$ |
| `RR01.nb` | $Y_{it}\sim\mathrm{NB}(E_{it}\theta_{it},\kappa)$ |
| `RR01.zip` | With probability $\pi$, $Y_{it}=0$. With probability $1-\pi$, $Y_{it}\sim\mathrm{Poisson}(E_{it}\theta_{it})$. |

For the negative binomial, the first argument is the conditional mean and the second is the size parameter. The conditional moments are

$$
\mathbb E[Y_{it}\mid\theta_{it},\kappa]=E_{it}\theta_{it},
\qquad
\mathrm{Var}(Y_{it}\mid\theta_{it},\kappa)
=E_{it}\theta_{it}+\frac{(E_{it}\theta_{it})^{2}}{\kappa}.
$$

For `zeroinflatedpoisson1`, the Poisson component can also produce zeros. Its mixture probabilities are

$$
\begin{aligned}
\Pr(Y_{it}=0)&=\pi+(1-\pi)\exp(-E_{it}\theta_{it}),\\
\Pr(Y_{it}=y)&=(1-\pi)\frac{(E_{it}\theta_{it})^{y}\exp(-E_{it}\theta_{it})}{y!},
\qquad y=1,2,\ldots .
\end{aligned}
$$

See the [R-INLA zero-inflated likelihood documentation](https://inla.r-inla-download.org/r-inla.org/doc/likelihood/zeroinflated.pdf).

The additional nonspatial Poisson fit `testGLM` uses the same $E_{it}$, the `farms_cattle` offset, and all five FAMD covariates:

$$
=\log(\texttt{farms cattle}_{it})+\alpha+\sum_{j=1}^{5}\beta_j\,\mathrm{Dim}_{j,i}
$$

## Space–time negative-binomial models

Each Type I–IV fit uses $Y_{it}\sim\mathrm{NB}(E_{it}\theta_{it},\kappa)$ and the predictor

$$
\log(\theta_{it})
=\log(F_{it})+\alpha+b_i+\gamma_t+\omega_t+\delta_{it}.
$$

The manuscript's $\gamma_t$ denotes the structured year effect and $\omega_t$ the unstructured year effect. In the script both appear as main effects in **all four** models. The interaction $\delta_{it}$ has two indices and determines the type. In the main effects, `f(id_year, ...)` defines $\gamma_t$ and `f(id_year1, model = "iid", ...)` defines $\omega_t$. The IID temporal main effect has a zero-mean Gaussian prior, with the centering requested in the formula. The structured main effect uses first differences $\gamma_t-\gamma_{t-1}$ for RW1 and second differences $\gamma_t-2\gamma_{t-1}+\gamma_{t-2}$ for RW2. Both structured main effects request scaling and constraints.

| Table 1 | R fit | Farm offset | $\gamma_t$ | Space–time interaction $\delta_{it}$ |
| --- | --- | --- | --- | --- |
| Type I (Eq. 1) | `RR_type1` | `log(farms_cattle)` | RW1 | IID over input rows via `id_id_year = 1:n()`, giving one term per district–year if the rows are unique by district and year |
| Type II (Eq. 2) | `RR_type2` | `log(Farm.N)` | RW1 | Independent RW1 trajectories by district via IID `id` grouped by `id_year2` with RW1 group structure |
| Type III (Eq. 3) | `RR_type3` | `log(Farm.N)` | RW1 | Independent Besag spatial fields by year via IID `id_year2` grouped by `ID` with Besag group structure |
| Type IV (Eq. 4) | `RR_type4` | `log(farms_cattle)` | RW2 | Besag spatial structure combined with RW1 year structure via Besag `ID.x` grouped by `id_year3` |

The interaction precision structures, up to their precision and scaling factors, are

$$
\begin{aligned}
R_{\mathrm{I}}   &= I_{|\mathcal D|},\\
R_{\mathrm{II}}  &= I_n\otimes R_{\mathrm{RW1}},\\
R_{\mathrm{III}} &= R_{\mathrm{Besag}}\otimes I_T,\\
R_{\mathrm{IV}}  &= R_{\mathrm{Besag}}\otimes R_{\mathrm{RW1}}.
\end{aligned}
$$

Here $n$ is the number of districts, $T$ is the number of year levels, and the grouped interactions are written with years varying fastest within district. $R_{\mathrm{Besag}}$ is the graph-based structure and $R_{\mathrm{RW1}}$ is the first-difference structure. The RW2 in Type IV applies to the year **main effect** only. The interaction uses RW1 in its year dimension. These matrices describe the dependence structure before applying constraints. See [R-INLA's group model controls](https://www.r-inla.org/learnmore/docs/reference/control.group.html).

### Final Type III model with FAMD covariates

The Type III candidate `RR_type3` uses the common space–time predictor above with $F_{it}$ taken from `Farm.N`, an RW1 year main effect, and the Type III interaction. The final multivariable model `RR_type3mod` includes the retained FAMD dimensions 1 and 3:

$$
\begin{aligned}
Y_{it}&\sim\mathrm{NB}(E_{it}\theta_{it},\kappa),\\
\log(\theta_{it})
&=\log(F_{it})+\alpha+b_i+\gamma_t+\omega_t+\delta_{it}^{(\mathrm{III})} +\beta_1\,\mathrm{Dim}_{1,i}+\beta_3\,\mathrm{Dim}_{3,i}
\end{aligned}
$$

| Term | R code in the final fit | Meaning |
| --- | --- | --- |
| $\log(F_{it})$ | `offset = log(Farm.N)` | Separate log farm-count offset. The script uses the `Farm.N` input column. |
| $\alpha$ | `-1 + intercept` | Overall intercept |
| $b_i$ | `f(id, model = "bym2", graph = SL_adj, ...)` | District effect combining the structured component $\nu_i$ and the independent district component $\upsilon_i$ with BYM2 weights |
| $\gamma_t$ | `f(id_year, model = "rw1", ...)` | Structured year main effect with first-order random-walk dependence |
| $\omega_t$ | `f(id_year1, model = "iid", ...)` | Unstructured year main effect shared by districts in year $t$ |
| $\delta_{it}^{(\mathrm{III})}$ | IID `id_year2` grouped by `ID` with Besag group structure | Spatially correlated district deviations within each year, with independent spatial fields across years |
| $\beta_1\,\mathrm{Dim}_{1,i}+\beta_3\,\mathrm{Dim}_{3,i}$ | `Dim_1 + Dim_3` | Fixed effects of the retained district-level FAMD scores |

The Type III label describes the interaction. The model also includes the structured and unstructured spatial and temporal main effects shown above. The count mean is $E_{it}\theta_{it}$, so the exposure $E_{it}$ multiplies the relative risk in the likelihood.

The script includes the two-covariate space–time fit and a separate five-covariate nonspatial Poisson fit. The manuscript describes backward selection from a five-covariate space–time model. That selection sequence is absent from the script. [Final R formula](https://github.com/geoepi/Sri-Lanka-Spatial-Temporal-Negative-Binomial-Model/blob/74b06b02976bd48884260128e9d1bded7f68867f/nbinomial_SL.R#L432-L465)

### Type III diagnostic refit

The later CPO/PIT call assigned to `form_III` refits Type III with `Farm.N` and uses `OB ~ -1 + ...` without the explicit `intercept` term. Its predictor is therefore the Type III predictor with $\alpha=0$ and no FAMD covariates. The subsequent observed-versus-predicted calculations extract fitted summaries from `RR_type3`, the earlier Type III fit that includes the intercept.

## Prior settings supplied by the script

For `pc.prec` with arguments $(u,p)$, the precision $\tau$ is assigned a penalized complexity prior with $\Pr(\tau^{-1/2}>u)=p$. See the [R-INLA PC precision prior documentation](https://inla.r-inla-download.org/r-inla.org/doc/prior/pc.prec.pdf).

| Term | Explicit prior setting |
| --- | --- |
| BYM2 precision $\tau_b$ | `pc.prec` with $(0.3/0.31,0.01)$ |
| BYM2 mixing $\phi$ | `pc` with $(0.5,2/3)$ |
| Structured temporal main effect $\gamma_t$ | `pc_rw`, with $(3,0.10)$ |
| IID temporal main effect $\omega_t$ and Type I interaction | `pc_prior`, with $(1,0.05)$ |
| Base component of Type II and III interactions | `pc_iid`, with $(0.8,0.05)$ |
| Base Besag component of Type IV interaction | `pc_prior`, with $(1,0.05)$ |
