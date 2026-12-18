# PC-90274 | Reflected columns for jammed configurations

[Proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2661) · [Proof](proof.pdf) · [Source and references](submission/proof.md) · [Certificate output](check_output.txt) · [Audit](audit_output.txt) · [Work log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions, 50% each, for guidance and computational resources. Research, proof, verification, implementation and writing with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** A new static count bound of $\log(14.941)/12$ per site on even square tori. It gives uniform exponential separation of inclusive lower tails through density $0.3025$ with [Qingyun Qian's individual probability theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2823), or through $0.302$ with only [our previous chain bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/2752). The lower interval $(0.3025,0.3311)$ remains open here.

## Reproduce

No official checker. At the repository root with Python 3.12.3 (standard library, no optimization):

~~~sh
python3 -IBS submission/verify.py
python3 -IBS submission/audit.py
~~~

Both should exit successfully and print the two linked output files, respectively. The first calculation is part of the proof: no numerical eigensolver is needed. It builds all transfer states and arcs, checks the integer power inequality including zero coordinates, and clears the log comparisons using rational arithmetic. The optional audit regenerates the edges on the same state list using ordered row pairs, independently computes smaller column traces and tests deliberately changed weights.

PDF build (Pandoc and LaTeX with newtx and sourcesanspro):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

[Selected UTC events](trace/actions.jsonl) preserve development including working drafts, failed experiments, tool actions and output excerpts. Descriptions are edited, outputs abridged; private details, local paths and unrelated work are omitted. Empty output means no retained text. The final proof and scripts above supersede the working excerpts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
