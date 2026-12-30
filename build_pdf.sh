#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export TEXMF="{/usr/share/texmf,/usr/share/texlive/texmf-dist}"
export TEXFORMATS="${PWD}/../..//work:"
export TEXMFOUTPUT="${PWD}/../..//work"
pandoc conical-helix-b-spline.md --from=gfm+tex_math_dollars --template=paper/template.tex --resource-path=. --standalone --no-highlight -o conical-helix-b-spline.tex
python3 - <<'PY'
p='conical-helix-b-spline.tex'
s=open(p).read()
import re
s=re.sub(r'\\section\{摘要\}\\label\{[^}]+\}', r'\\section*{摘要}', s, count=1)
s=re.sub(r'\\section\{Abstract\}\\label\{[^}]+\}', r'\\section*{Abstract}', s, count=1)
open(p,'w').write(s)
PY
xelatex -fmt=xelatex -interaction=nonstopmode -halt-on-error -output-directory=paper conical-helix-b-spline.tex >/tmp/conical-helix-xelatex-1.log
xelatex -fmt=xelatex -interaction=nonstopmode -halt-on-error -output-directory=paper conical-helix-b-spline.tex >/tmp/conical-helix-xelatex-2.log
cp paper/conical-helix-b-spline.pdf ./conical-helix-b-spline.pdf
