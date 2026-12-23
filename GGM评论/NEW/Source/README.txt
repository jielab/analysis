Source data and code for Figures 1 and 2
The two sides of urban greening
A Guns, Germs and Steel framework for tracking ecosystem services and mosquito risk

Reproduction
Keep draw_figures.mjs and Figure_1_data.csv together. In that directory, run

    node draw_figures.mjs

This writes two SVG files in a sibling directory named Figures. No third-party Node packages or external data downloads are needed. To create the SVG, PDF and PNG versions together, put Inkscape on the executable search path and run

    node draw_figures.mjs --export

The exports were checked with Node.js 24.24.0 and Inkscape 1.4. The SVG requests Arial, Helvetica or a sans-serif fallback. The supplied PDFs embed Liberation Sans. Fonts may differ on other systems. The code overwrites output files of the same names. Use a separate copy for regeneration.

Figure 1
Each row of the UTF-8 CSV contains a published summary. A blank interval field means that no interval is plotted. The DOI and locator identify the source. The code uses the first six columns in their supplied order.

Panel a uses the reported air temperatures from the weather-station subset in Leiden. Panel b uses mosquito counts from the six park and residential pairs. For each row the plotted share is the count for one setting divided by the sum of the counts in that row. Each life stage was sampled separately. The plot contains no estimates of stage-to-stage survival, mosquito movement or pathogen transmission.

Panel c shows published post-deployment mosquito abundance and symptomatic, virologically confirmed dengue estimates from two analyses of the same Yogyakarta trial. Point estimates and confidence limits are positioned on a logarithmic scale. The measures have different definitions and are displayed separately. The reported protective efficacy in the text is taken directly from the clinical trial report.

Figure 2
The three questions and the two-by-two matrix represent the authors' proposal. They use no observed values. The 20-record example in the text is hypothetical.

Sources
Krol et al. 2024  https://doi.org/10.1186/s13071-024-06120-z
Tantowijoyo et al. 2022  https://doi.org/10.1371/journal.pntd.0010284
Utarini et al. 2021  https://doi.org/10.1056/NEJMoa2030243
