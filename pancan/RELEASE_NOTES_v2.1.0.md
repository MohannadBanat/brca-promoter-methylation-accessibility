## Version 2.1.0: manuscript build consolidated

The code that builds the manuscript from the results now sits in one folder, `pancan/paper/`: the keyed text
(`manuscript_keyed.md`), the reference library (`refs.py`), the table filling and number checks (`build_source.py`), the
Word build (`build_docx.py`), the supplementary tables (`build_supplementary.py`) and the STROBE checklist
(`reporting_checklist.py`). Earlier format-specific build variants were removed; they remain in the version history.

Nothing else changed: the analysis code, both committed analysis plans and their SHA-256 hashes, the deviations logs, the
data manifests, the results and the figures are identical to version 2.0.0. Every number check passes against the
unchanged result files.
