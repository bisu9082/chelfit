# Use of generative AI in this work

This file is the stage-by-stage account referred to in the Methods section and the
Acknowledgements of the article, and in the submission cover letter. It is deposited so that
the extent of model assistance can be checked rather than taken on trust.

**Model**: Claude Opus 5 (Anthropic), used interactively through a chat interface with file,
shell and web-access tools, over multiple sessions between September and December 2026.

**Operators**: the authors. The model executed no step autonomously; each was specified,
inspected and accepted or rejected by the authors.

---

## What the model did, by stage

| Stage | What the model was asked to do | What the authors did |
|---|---|---|
| Topic selection | Survey the authors' prior work and the chelator literature, and identify a question answerable without new experiments | Set the constraint (in silico only), chose among the candidate questions |
| Literature collection | Query the Semantic Scholar API from ten seed papers; screen titles and abstracts against a controlled vocabulary of 28 chelator cores; retrieve open-access full texts through the Europe PMC REST API | Set inclusion criteria, reviewed the candidate pool |
| Data transcription | Read each retrieved full text and transcribe affinity values one at a time into a Python source file, with per-row source DOI | Spot-checked values against sources; the deposited `build_dataset.py` carries every value with its DOI for independent checking |
| Descriptors | Implement classical descriptors; build metal–chelate complexes from SMILES with RDKit; optimise with GFN2-xTB/ALPB; verify coordination modes | Specified the descriptor set and the verification criterion |
| Analysis | Implement the matched-set centring, LOPO validation, permutation null, bootstrap intervals, injection power analysis and the energy-term × solvation comparison | Specified the validation design; required that no result be reported without a reproducing script |
| Figures | Write the figure-generation scripts and produce Fig. 1–4 and Fig. S1–S4 | Directed the design, required measurement of printed type size, rejected earlier versions |
| Text | Draft and revise the article, ESI and cover letter | Set the framing, reviewed and edited every section, fixed the author list and affiliations |
| References | Compile candidates and verify every DOI against CrossRef | Set the verification requirement |

## Instructions that shaped the work

The authors operated the model under a standing instruction set that forbids fabricated data,
fabricated DOIs and reported results from analyses that were not actually run, and that requires
every number to come from a real API call or a primary source, with `[collection failed: reason]`
recorded where a value could not be obtained. Several defects were found and corrected under that
rule during preparation, including:

- a quantum-chemical descriptor that proved to be a restatement of the metal's formal charge
  (*r* = −0.914), replaced by a DOTA-referenced ligand-exchange energy;
- figure statistics that had been written into the plotting scripts as literals rather than
  computed, replaced by values read from the analysis output;
- stale gas-phase numbers that had survived into the text after the analysis moved to solvated
  descriptors;
- figures drawn at 16 cm and placed in an 8.8 cm column, printing axis labels at about 4 pt.

## What this does not cover

The model did not design or perform any laboratory experiment; none was performed. All affinity
values are transcribed from published literature and carry their source DOI. The interpretation,
the claims made, and the decision to submit are the authors'.

## Verification

Running the deposited pipeline from the deposited data reproduces every number and figure in the
article and the ESI. `code/audit_numbers.py` cross-checks each reported value against the JSON
written by the analysis scripts.
