# ENEM before and after ChatGPT: a principal component analysis read through angles

Did the arrival of ChatGPT change how Brazilian students' essay scores relate to their objective test scores? This project applies principal component analysis (PCA) to the nine scores of ENEM, Brazil's national high school exam, in five editions (2019, 2022, 2023, 2024 and 2025), and compares the structure of the scores before and after November 2022.

The report (in Portuguese) is [`P2_relatorio.pdf`](P2_relatorio.pdf). It was written for ME731 (Multivariate Analysis) at IMECC, Unicamp, in the second semester of 2026.

## Motivation

Recent experiments suggest that writing with an AI assistant can weaken what people do on their own. Kosmyna et al. (2025) call this "cognitive debt", and Bastani et al. (2025) found that students who practiced with a ChatGPT-like tool scored 17% lower once access was removed. Those studies are small and short. ENEM offers population-scale data, and its timing fits: the 2022 edition was held on November 13 and 20, and ChatGPT was released ten days later. The ENEM essay is handwritten in the exam room, so it measures what a student can do alone.

## Data

- **Source:** ENEM microdata published by INEP.
- **Unit:** the municipality of the student's school. School codes are not available in the 2019, 2022 and 2023 microdata.
- **Students kept:** present in all four objective tests, essay without a zero-score issue (off topic, copied, blank and so on), and school municipality reported. In practice this keeps students who were finishing high school.
- **Municipalities kept:** at least 30 students in every year, which gives 2,000 municipalities (1,866 for public schools and 517 for private schools).
- **Variables:** the four objective tests (natural sciences, humanities, languages, mathematics) and the five essay competencies (C1 formal written Portuguese, C2 understanding of the topic, C3 argumentation, C4 cohesion, C5 intervention proposal).

The municipality averages are in [`dados_por_rede/`](dados_por_rede), one file per year. Columns: `MUN` (IBGE municipality code), `rede` (`total`, `publica` or `privada`), `n` (number of students), the nine mean scores (`CN`, `CH`, `LC`, `MT`, `C1` to `C5`), `privada` (share of private school students) and `ano` (year).

## Method

PCA is run on the correlation matrix of the nine scores in each year, and every result is read as an angle:

- the angle between a score and a component, since their correlation is the cosine of that angle (`cos θ = e_ik √λ_i`);
- the angle between two scores, `arccos(r)`;
- the angle between the same component in two different years, `arccos|e_a' e_b|`, plus the principal angles between the PC1–PC2 planes;
- a comparison of the municipality maps of two years after the best rotation of one onto the other.

Uncertainty comes from the large-sample interval for eigenvalues in Johnson and Wichern and from a bootstrap over municipalities (1,000 resamples). The 2022 edition is the reference. 2019 is a second pre-AI year, used to measure how much the structure changes between two editions without AI. The analysis is repeated separately for public and private schools, because a cash incentive program (Pé-de-Meia) brought many more public school students to the exam from 2024 on.

## Main results

- **PC1** is overall performance and explains 81% to 83% of the variance every year. **PC2** (12% to 14%) contrasts the objective tests with the essay.
- Relative to 2022, the PC2 direction rotated 5.3° in 2023, 6.1° in 2024 and 8.5° in 2025, far above the bootstrap noise level of 1.5°. However, it had already rotated 5.0° between 2019 and 2022, two years without AI.
- Within each school network, the weight of PC2 and the angle between objective tests and essay peaked in 2023. In private schools, which concentrate the higher-income students who use AI the most, both were back near their 2019 levels by 2025. The PC2 direction keeps rotating in public schools (6.3°, 8.3° and 9.2°), which coincides with the change in who takes the exam.
- **Conclusion:** the structure of ENEM scores did change after 2022, but not in the way a large-scale cognitive debt would predict. Without the 2019 benchmark, every post-2022 change would have looked like an AI effect.

## Repository structure

```
analise.R            R script: reads the data, prints every number in the report and saves the figures
dados_por_rede/      municipality averages by year (total, public and private schools)
figuras/             figures produced by analise.R
P2_relatorio.pdf     final report (Portuguese)
relatorio/           LaTeX source of the report and the figures it uses
```

## How to reproduce

You need R (version 4.2 or later) and an internet connection. The script installs any missing packages (`data.table`, `dplyr`, `tidyr`, `readr`, `ggplot2`, `patchwork`, `ggrepel`), reads the five CSV files directly from this repository and writes the figures to `figuras/`.

```bash
Rscript analise.R
```

The bootstrap uses a fixed seed (`set.seed(236312)`), so every run gives the same numbers as the report. The full run takes a few minutes.

To rebuild the PDF, compile `relatorio/relatorio.tex` with pdfLaTeX (or upload the `relatorio/` folder to Overleaf).

## References

- Bastani, H. et al. (2025). Generative AI without guardrails can harm learning: evidence from high school mathematics. *PNAS*, 122(26), e2422633122.
- INEP. Microdados do Exame Nacional do Ensino Médio (ENEM).
- Johnson, R. A. and Wichern, D. W. (2007). *Applied Multivariate Statistical Analysis*, 6th ed. Pearson.
- Kosmyna, N. et al. (2025). Your brain on ChatGPT: accumulation of cognitive debt when using an AI assistant for essay writing task. arXiv:2506.08872.

The full reference list is in the report.

## Author

Thales de Souza Crivillari, Statistics, IMECC, Unicamp.
