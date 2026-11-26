<!-- logo:header:start -->
<p align="center">
  <a href="https://www.fz-juelich.de/en/ice/ice-2">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/FZJ-IEK3-VSA/README_assets/v.1.0.0/ICE2_Logos/JSA-Header-dark.svg">
      <img src="https://raw.githubusercontent.com/FZJ-IEK3-VSA/README_assets/v.1.0.0/ICE2_Logos/JSA-Header.svg" alt="Jülich Systems Analysis" height="80">
    </picture>
  </a>
</p>
<!-- logo:header:end -->

# JLMacro

**Multi-Region Dynamic General-Equilibrium Macroeconomics in Julia**

A multi-region, dynamic macroeconomic CGE model built on [MPSGE.jl](https://github.com/anthofflab/MPSGE.jl) and solved with [PATHSolver](https://github.com/chkwon/PATHSolver.jl). It calibrates to a base-year input–output dataset and covers production (KLEMS nesting), Armington trade, labour and unemployment, households, fiscal and debt dynamics, and a carbon module.

## Dependencies

Julia (developed and tested against 1.12), and the registered packages pinned in `Project.toml`: [MPSGE.jl](https://github.com/anthofflab/MPSGE.jl) (pinned to 0.7.1), [PATHSolver.jl](https://github.com/chkwon/PATHSolver.jl), [JuMP.jl](https://github.com/jump-dev/JuMP.jl), [DataFrames.jl](https://github.com/JuliaData/DataFrames.jl), [Arrow.jl](https://github.com/apache/arrow-julia), [CSV.jl](https://github.com/JuliaData/CSV.jl), JSON, and the standard-library `Test`. PATHSolver also needs a PATH licence (see below).

## Install

```julia
julia --project=JLMacro -e 'using Pkg; Pkg.instantiate()'
```

This installs the pinned dependencies. PATH needs a licence — set your own before running:

```bash
export PATH_LICENSE_STRING="...your PATH licence..."
```

## Quick start

```julia
include("JLMacro/src/bootstrap.jl")

d  = load_data("JLMacro/data/example_small")   # minimal example dataset
mm = build_model(d, ModelOptions())            # build the model
run_dynamics(mm, DynOptions())                 # solve the dynamic path
```

Key entry points: `load_data` (`src/data.jl`), `build_model` (`src/model.jl`), `run_dynamics` (`src/dynamics.jl`), `run_montecarlo` (`src/montecarlo.jl`).

## Data

Base-year calibration fixtures live in [`data/`](data/) as Arrow files, with generic region names (`RegionA`, `RegionB`, …, plus `RoW` for the rest of the world). `example_small.arrow` is a compact three-region dataset; `example_big.arrow` adds a fourth region and the full institutional accounts. Calibration constants are in `data/parameters.json`. Example data are derived from a subset of EXIOBASE together with Eurostat, OECD and IMF accounts (see References, items 4 and 13–15).

## Tests

```bash
julia --project=JLMacro JLMacro/test/runtests.jl
```

Run a single file with `julia --project=JLMacro JLMacro/test/runtests.jl <name>`.

## Licence

The licence for this software is described in the LICENSE file. The example data licence is different; see [4] and the [EXIOBASE licence file](https://zenodo.org/records/15689391/preview/LICENSE.txt) for the authoritative conditions.

## References

1. Ross, A. G., Lecca, P., & Swales, J. K. (2026). Evaluating the socio-economic impacts of the energy system transition: the implications of wage-setting mechanisms. *Energy Research & Social Science*, 140, 104946. <https://doi.org/10.1016/j.erss.2026.104946>

2. Ross, A. G., McGregor, P. G., & Swales, J. K. (2024). Labour market dynamics in the era of technological advancements: The system-wide impacts of labour augmenting technological change. *Technology in Society*, 77, 102539. <https://doi.org/10.1016/j.techsoc.2024.102539>

3. Lecca, P., McGregor, P. G., & Swales, J. K. (2013). Forward-looking and myopic regional Computable General Equilibrium models: How significant is the distinction? *Economic Modelling*, 31, 160–176. <https://doi.org/10.1016/j.econmod.2012.11.010>

4. Stadler, K., Wood, R., Bulavskaya, T., Södersten, C.-J., Simas, M., Schmidt, S., Usubiaga, A., Acosta-Fernández, J., Kuenen, J., Bruckner, M., Giljum, S., Lutter, S., Merciai, S., Schmidt, J. H., Theurl, M. C., Plutzar, C., Kastner, T., Eisenmenger, N., Erb, K.-H., … Tukker, A. (2018). EXIOBASE 3: Developing a time series of detailed environmentally extended multi-regional input–output tables. *Journal of Industrial Ecology*, 22(3), 502–515. <https://doi.org/10.1111/jiec.12715>. Data set: EXIOBASE 3 (3.9.6). Zenodo. <https://doi.org/10.5281/zenodo.15689391>

5. McGregor, P. G., Swales, J. K., & Yin, Y. P. (1996). A long-run interpretation of regional input–output analysis. *Journal of Regional Science*, 36(3), 479–501. <https://doi.org/10.1111/j.1467-9787.1996.tb01113.x>

6. Harrigan, F., McGregor, P. G., Dourmashkin, N., Perman, R., Swales, J. K., & Yin, Y. P. (1991). AMOS: A macro–micro model of Scotland. *Economic Modelling*, 8(4), 424–479. <https://doi.org/10.1016/0264-9993(91)90028-M>

7. Di Pietro, F., Lecca, P., & Salotti, S. (2021). Regional economic resilience in the European Union: a numerical general equilibrium analysis. *Spatial Economic Analysis*, 16(3), 287–312. <https://doi.org/10.1080/17421772.2020.1846768>

8. Rutherford, T. F. (1999). Applied general equilibrium modeling with MPSGE as a GAMS subsystem: An overview of the modeling framework and syntax. *Computational Economics*, 14(1–2), 1–46. <https://doi.org/10.1023/A:1008655831209>

9. Dirkse, S. P., & Ferris, M. C. (1995). The PATH solver: a nonmonotone stabilization scheme for mixed complementarity problems. *Optimization Methods and Software*, 5(2), 123–156. <https://doi.org/10.1080/10556789508805606>

10. Lubin, M., Dowson, O., Dias Garcia, J., Huchette, J., Legat, B., & Vielma, J. P. (2023). JuMP 1.0: Recent improvements to a modeling language for mathematical optimization. *Mathematical Programming Computation*, 15(3), 581–589. <https://doi.org/10.1007/s12532-023-00239-3>

11. Armington, P. S. (1969). A theory of demand for products distinguished by place of production. *Staff Papers (International Monetary Fund)*, 16(1), 159–178. <https://doi.org/10.2307/3866403>

12. Barbero, J., Christensen, M., Conte, A., Di Comite, F., Diaz-Lanchas, J., Diukanova, O., Lecca, P., Mandras, G., Persyn, D., & Sakkas, S. (2018). *RHOMOLO V3: A spatial modelling framework* (EUR 29229 EN). Publications Office of the European Union, Luxembourg. <https://doi.org/10.2760/671622>

13. Eurostat. (2026). *Eurostat database* — Labour Force Survey (`lfsa_urgaed`, `lfsa_agaed`), government finance (`gov_10a_taxag`), national accounts (`nasa_10_nf_tr`), balance of payments (`bop_c6_a`, `bop_fdi6_inc`), and exchange rates (`ert_bil_eur_a`). European Commission, Luxembourg. <https://ec.europa.eu/eurostat/data/database>

14. OECD. (2026). *FDI income by counterpart area*, BMD4 (dataflow `DSD_FDI@DF_FDI_INC_CTRY`) [Data set]. OECD Data Explorer, Paris. <https://data-explorer.oecd.org>

15. International Monetary Fund. (2026). *Direct Investment Positions by Counterpart Economy (DIP) and Portfolio Investment Positions by Counterpart Economy (PIP)* [Data set]. IMF Data, Washington, DC. <https://data.imf.org>

16. Gechert, S., Havránek, T., Iršová, Z., & Kolcunová, D. (2022). Measuring capital–labor substitution: The importance of method choices and publication bias. *Review of Economic Dynamics*, 45, 55–82. <https://doi.org/10.1016/j.red.2021.05.003>

17. Karabarbounis, L., & Neiman, B. (2014). The global decline of the labor share. *Quarterly Journal of Economics*, 129(1), 61–103. <https://doi.org/10.1093/qje/qjt032>

18. Antoszewski, M. (2019). Wide-range estimation of various substitution elasticities for CES production functions at the sectoral level. *Energy Economics*, 83, 272–289. <https://doi.org/10.1016/j.eneco.2019.07.016>

19. Koesler, S., & Schymura, M. (2015). Substitution elasticities in a constant elasticity of substitution framework: Empirical estimates using nonlinear least squares. *Economic Systems Research*, 27(1), 101–121. <https://doi.org/10.1080/09535314.2014.926266>

20. Koetse, M. J., de Groot, H. L. F., & Florax, R. J. G. M. (2008). Capital–energy substitution and shifts in factor demand: A meta-analysis. *Energy Economics*, 30(5), 2236–2251. <https://doi.org/10.1016/j.eneco.2007.06.006>

21. Peter, A., & Ruane, C. (2023). *The aggregate importance of intermediate input substitutability* (NBER Working Paper 31233). National Bureau of Economic Research. <https://doi.org/10.3386/w31233>

22. Stern, D. I. (2012). Interfuel substitution: A meta-analysis. *Journal of Economic Surveys*, 26(2), 307–331. <https://doi.org/10.1111/j.1467-6419.2010.00646.x>

23. Katz, L. F., & Murphy, K. M. (1992). Changes in relative wages, 1963–1987: Supply and demand factors. *Quarterly Journal of Economics*, 107(1), 35–78. <https://doi.org/10.2307/2118323>

24. Ciccone, A., & Peri, G. (2005). Long-run substitutability between more and less educated workers: Evidence from U.S. states, 1950–1990. *Review of Economics and Statistics*, 87(4), 652–663. <https://doi.org/10.1162/003465305775098233>

25. Card, D., & Lemieux, T. (2001). Can falling supply explain the rising return to college for younger men? A cohort-based analysis. *Quarterly Journal of Economics*, 116(2), 705–746. <https://doi.org/10.1162/00335530151144140>

26. Havránek, T., Iršová, Z., Laslopová, L., & Zeynalova, O. (2024). Publication and attenuation biases in measuring skill substitution. *Review of Economics and Statistics*, 106(5), 1187–1200. <https://doi.org/10.1162/rest_a_01227>

27. Hertel, T. W., Narayanan G., B., & McDougall, R. A. (2012). Behavioral parameters. In B. Narayanan G., A. Aguiar, & R. McDougall (Eds.), *Global Trade, Assistance, and Production: The GTAP 8 Data Base* (ch. 14). Center for Global Trade Analysis, Purdue University.

28. Hertel, T. W., Hummels, D., Ivanic, M., & Keeney, R. (2004). *How confident can we be in CGE-based assessments of free trade agreements?* (NBER Working Paper 10477). National Bureau of Economic Research. <https://doi.org/10.3386/w10477>

29. Zeitsch, J., McDougall, R., Jomini, P., Welsh, A., Hambley, J., Brown, S., & Kelly, J. (1991). *SALTER: A general equilibrium model of the world economy* (SALTER Working Paper 4). Industry Commission, Canberra.

30. Chetty, R., Guren, A., Manoli, D., & Weber, A. (2011). Are micro and macro labor supply elasticities consistent? A review of evidence on the intensive and extensive margins. *American Economic Review*, 101(3), 471–475. <https://doi.org/10.1257/aer.101.3.471>

31. Acemoglu, D., & Restrepo, P. (2019). Automation and new tasks: How technology displaces and reinstates labor. *Journal of Economic Perspectives*, 33(2), 3–30. <https://doi.org/10.1257/jep.33.2.3>


<p align="left">
  <!-- logo:helmholtz:start -->
  <a href="https://www.helmholtz.de/en/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/FZJ-IEK3-VSA/README_assets/v.1.0.0/Helmholtz_Logos/Helmholtz-Logo-White-RGB.svg">
      <img src="https://raw.githubusercontent.com/FZJ-IEK3-VSA/README_assets/v.1.0.0/Helmholtz_Logos/Helmholtz-Logo-Dark-Blue-RGB.svg" alt="Helmholtz Association" width="200">
    </picture>
  </a>
  <!-- logo:helmholtz:end -->
</p>
