# Data and image credits

## Scroll 1

Data used in the preparation of this article were obtained from the **EduceLab-Scrolls** dataset. Scroll 1 is PHerc. Paris 4. Copyright EduceLab / The University of Kentucky. The Vesuvius Challenge distributes these CT cubes with harmonized instance annotations. We thank the scanning and annotation teams.

Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT*. [doi:10.48550/arXiv.2304.02084](https://doi.org/10.48550/arXiv.2304.02084).

- [Official license and citation instructions](https://scrollprize.org/data#licenses)
- [Public datasets](https://scrollprize.org/data_datasets)
- [Instance label directory](https://dl.ash2txt.org/full-scrolls/Scroll1/PHercParis4.volpkg/volumetric-instance-labels/)
- [Exact local experiment and archive checksum](bench/PROTOCOL.md)

The scan-derived images and tables under `evidence/` are provided under [Creative Commons Attribution-NonCommercial 4.0 International](https://creativecommons.org/licenses/by-nc/4.0/). Retain credit and note modifications when reusing this material. The images crop sections, normalize contrast, plot computed surface intersections and outline reference material. Surface views resample intensities along estimated normals and enhance local variation. Colored maps are point classifications against instance masks. These transformations are for evaluating geometry. No ink classifier, text tracing or transcription was used.

Download the archive separately for local research. There are no CT volumes, instance volumes, solved real-data meshes or interactive pages containing scans in this repository. A locally generated review HTML contains an embedded copy of image data from your input. Share it only if your data terms permit that.

## Code

The original Two Slices implementation, benchmark scripts and synthetic example use the [MIT license](LICENSE). The comparative study calls an optional separate checkout of [RectoBridge by SuperSourApple](https://github.com/SuperSourApple/recto-bridge/tree/4119cb0a983d4cd775e274ac1528485af1898709), distributed by its author under MIT. No third-party solver source or model weights are bundled. The Vesuvius Challenge and the comparison project have not endorsed this work.

The project owner authorized the research and public release. OpenAI Codex carried out algorithm development, implementation, experiments, plotting and drafting. Treat the study as an independent computational experiment pending external review.
