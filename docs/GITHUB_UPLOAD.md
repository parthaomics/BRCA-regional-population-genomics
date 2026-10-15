# Uploading the source archive

1. Extract the supplied ZIP. Its `BRCA_GitHub_Analysis` directory is the
   repository root; it contains README.md, analysis_scripts, tools and metadata.
2. Run `python tools/verify_reference_results.py` from that directory before
   making edits. Preserve the dated ZIP as the original archival copy.
3. Review the documented remaining reproduction gaps, choose an approved code
   license, and add the agreed authors and final manuscript citation. Do not
   publish claims of a fully rerun pipeline until such a rerun has passed.
4. Create the GitHub repository and upload the extracted contents, including
   the provenance and reference_results directories. Uploading only the ZIP or
   ALL_ANALYSIS_CODE.txt is less useful than browsable individual source files.
5. Keep downloaded genotypes, virtual environments and large annotation files
   outside Git. They are not included in this package. The .gitignore anchors
   project-output exclusions at the root so reference_results remain tracked.
6. After checking the public repository contents, create a versioned release.
   Add that URL to the manuscript's code-availability statement only once it
   exists. A DOI can subsequently be obtained through an archival repository.

Example local Git commands, executed inside the extracted directory after review:

```bash
git init
git add .
git status --short
git commit -m "Archive BRCA regional population genomics analysis"
```

Configure the destination repository URL and push separately. No repository has
been created or published by preparing this package.
