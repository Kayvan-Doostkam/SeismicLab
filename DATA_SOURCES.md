# Motion sources and rights

The download helper fetches local copies from the links below. The GitHub distribution does not redistribute accelerograms. Verify each provider's terms before downloading, using or sharing. No permission to redistribute these records is asserted. The MIT license does not cover them. Retain attribution including Japan Meteorological Agency (JMA) and identify extraction, conversion and scaling in any permitted reuse. Manrope and Vazirmatn are distributed separately under the included SIL OFL notices.

* [El Centro 1940 NS](https://github.com/OpenSees/OpenSees/blob/7c26b36b711664930be16e585a7daa82d6a5a918/EXAMPLES/ExampleScripts/elCentro.AT2): OpenSees example, Peknold version in g, 1559 samples every 0.02 s. Not a raw instrument trace.
* [Kobe 1995, JMA 193](https://www.data.jma.go.jp/eqev/data/kyoshin/jishin/hyogo_nanbu/dat/H1171931.csv): 17996 samples every 0.02 s.
* [Tohoku 2011, JMA E06 Sendai](https://www.data.jma.go.jp/eqev/data/kyoshin/jishin/110311_tohokuchiho-taiheiyouoki/data/L311E061.csv): 36000 samples every 0.01 s.
* Both JMA files: skip seven header lines, extract NS (first column) in gal, store at five and three decimal places respectively. Divide by 980.665 for g at load time.
* [Loma Prieta 1989, Gilroy Array 3](https://www.strongmotioncenter.org/vdc/scripts/event.plx?evt=24): [secondary collection](https://github.com/mowenc/Near-fault-and-far-field-ground-motion-FEMA-P695-) Far-Field Record Set.zip, RSN767_LOMAP_G03000.txt, 7989 samples every 0.005 s in g, absolute peak 0.555024 g. Count and peak agree with the accompanying workbook. This is not an official FEMA download or an independent sample-level match to [PEER NGA-West2](https://ngawest2.berkeley.edu/). For research, obtain RSN767 from PEER under its terms and compare the same processed component before use.

SHA-256 fingerprints in sl_motion.py apply to local files with LF endings after the transformations above. Matching establishes reproducibility of that copy, not physical accuracy, licensing or equivalence across processing versions.
