### Astra on the Moho data (28 Nov): enough for ordinary crust, too little for thick roots; how pass 122's test should run

The user asked Astra (the reviewer) about the data recorded in journal 171. Summary of the answer; nothing is adopted.

- **What the data can decide.** On p5c's continental-land mask, with CRUST1.0's crystalline thickness defining the
  bins, the regional datasets together cover 36.1% of Earth's land in the 30–45 km bin but only 1.5% in the 55–80 km
  bin. They can test whether CRUST1.0's thickness errors feed the high middle on ordinary crust. They cannot decide the
  thick roots.
- **How to use each source.**
  - **USGS US and Canada:** the primary test, with 9,049 cells in the 30–45 km bin. Lead with the lower 48 (Shen &
    Ritzwoller's USArray inversion), and read Alaska and Canada separately (different source surveys).
  - **AusMoho points:** the second test, with 1,380 cells in that bin. Keep each point's method and quality weight;
    the journal 171 importer averages picks equally and must change. The USGS Australia grid is interpolated from
    AusMoho, so comparing points against grid measures the interpolation's effect.
  - **Grad Europe:** a broad cross-check (8,932 cells). Read the well-constrained areas separately, using its
    uncertainty grid. Its survey ancestry shared with CRUST1.0 is unresolved.
  - **Alps receiver functions:** a local root check only. Only 10 raw picks reach 55 km.
  - **Szwillus:** a global sensitivity test (overlaps CRUST1.0's sources).
- **Two details.**
  - The 2–6 km scatter between products is disagreement, not a measured CRUST1.0 error bar. Either product, the
    spatial averaging and the vertical reference all contribute.
  - Crystalline thickness on land is Moho depth + elevation − sediment for a depth below sea level, and Moho depth −
    sediment for a depth below the surface. The USGS metadata leaves its reference level ambiguous, which matters most
    in mountains.
- **The test.** Use the same low-elevation cells, averaged to CRUST1.0's 1° scale. First change only which estimate
  assigns the bins. Then put that estimate into the height law and recompute the unbinned spread.
  - If the bin trend weakens but the spread survives, sorting on noisy thickness explains part of the apparent slope.
  - If the spread also shrinks on the lower 48 and the Australian measured points, the input thickness distribution
    contributes to the high middle.
- **The remaining gap.** No independent, datum-documented coverage of broad 55–80 km roots (Tibet, the central Andes)
  exists here. Seek it before using the plateau result to change the 'pressure' densification.

Consequences for pass 122: the ordinary-crust test (Astra's test 1) runs on the lower 48 first, then the AusMoho
points (weighted by method and quality), with Alaska, Canada, Grad and Szwillus reported separately. The importer
gains the points' weights and both reference-level readings. No densification arm is built on the thick-root result
until thick-root data are found.
