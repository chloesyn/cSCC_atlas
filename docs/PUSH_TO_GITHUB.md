# Pushing to the existing private repo (chloesyn/cSCC_atlas)
git clone https://github.com/chloesyn/cSCC_atlas.git && cd cSCC_atlas
git mv cmd.R legacy/cmd.R 2>/dev/null || (mkdir -p legacy && git mv cmd.R legacy/cmd.R)
unzip -o ../cscc-atlas.zip && cp -r cscc-atlas/. . && rm -rf cscc-atlas   # overwrites README.md
git add -A && git status                      # review before committing
git commit -m "Reorganise into config-driven pipeline: QC, RPCA integration, annotation, benchmark"
git push origin main
