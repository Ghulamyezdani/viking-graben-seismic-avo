# References

1. Keys, R. G. and Foster, D. J. (eds), 1998. *Comparison of Seismic Inversion Methods on a Single Real Data Set.* SEG Open File Publications No. 4. doi:10.1190/1.9781560802082. (Cited as the data source; I did not have access to the full book.)
2. Mobil AVO Viking Graben Line 12, data record. Zenodo. https://zenodo.org/records/23481108
3. Lumley, D., Nichols, D., Ecker, C., Rekdal, T. and Berlioux, A. *Amplitude-preserved processing and analysis of the Mobil AVO data set.* Stanford Exploration Project, report SEP-84. https://sepwww.stanford.edu/data/media/public/docs/sep84/david1/paper_html/index.html
4. Madiba, G. B. and McMechan, G. A., 2003. Processing, inversion, and interpretation of a 2D seismic data set from the North Viking Graben, North Sea. *Geophysics*, 68(3), 837–848. doi:10.1190/1.1581036. (Abstract only.)
5. Macedo, I., 2015. Master's dissertation on seismic wavelet estimation and well ties. Federal University of Pará. https://repositorio.ufpa.br/server/api/core/bitstreams/28c0654d-940e-420a-9515-83af91dacf63/content
6. SEG Wiki. *Processing sequence for AVO analysis.* https://wiki.seg.org/wiki/Processing_sequence_for_AVO_analysis
7. SEG Wiki. *Open data.* https://wiki.seg.org/wiki/Open_data
8. *Velocity model estimation* page scan supplied with the dataset (`Mobil_migration_well_logs.pdf`), used to match well names.
9. Software: NumPy, SciPy, Numba, Matplotlib, segyio (open source).

The standard equations in Chapter 2 (moveout, Zoeppritz, two-term AVO, Gardner, Backus, Radon and Kirchhoff) are textbook methods. I wrote my own code for them and tested it on synthetic data.

## Data terms

The Zenodo record lists the dataset as public domain and asks users to cite Keys and Foster (1998).
