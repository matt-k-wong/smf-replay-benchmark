# Measured coin and key spectra

[object-spectra.csv](object-spectra.csv) transcribes the three complex magnetic polarizability tensor eigenvalues and measured frequency from each of 16 published workbooks. It contains 12 coins, four keys, and 28 frequency points per object. Frequencies are in Hz. Complex values are stored as their real and imaginary columns in the original eigenvalue order and units. The dataset notes that column ordering can change and supplies no eigenvectors.

Source members are the `.xlsx` files directly under `Coins/Measurement_Data/` and `Keys/Measurement_Data/` in the archive. Only these members and the archive notes were read. Members were obtained using HTTP range requests and validated against the ZIP member CRCs. The CSV SHA-256 is `fe92f277bc603a833dd17336c42088657a7cc63f6902a311d10d8ed8ab03d62b`.

Source credit goes to James Elgy, Paul D. Ledger, John L. Davidson, Toykan Özdeğer, and Antony Peyton for their 2023 data accompanying *Computations and Measurements of the Magnetic Polarizability Tensor Characterisation of Highly Conducting and Magnetic Objects*, CC BY 4.0. The table changes presentation only, from separate workbooks containing complex text to one CSV containing numeric components. [Zenodo record](https://zenodo.org/records/8139157) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[Analysis and use in the synthetic replay](../replay/measured-spectra.md)
