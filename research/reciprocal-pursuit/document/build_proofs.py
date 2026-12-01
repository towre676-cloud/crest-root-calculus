#!/usr/bin/env python3
"""Build complete PDF and native-MathML HTML without network dependencies."""
from pathlib import Path
import hashlib
import html
import json
import os
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
BUILD = HERE / 'build'
BUILD.mkdir(exist_ok=True)
WEB = ROOT / 'web'
WEB.mkdir(exist_ok=True)
PREVIOUS = ROOT.parent / 'mordell-machinery' / 'document'
ENV = os.environ.copy()
ENV['TEXMF'] = '{/usr/share/texlive/texmf-dist,/usr/share/texmf}'
ENV['TEXMFVAR'] = str(HERE / 'texmf-var')
ENV['TEXMFCONFIG'] = str(HERE / 'texmf-config')
ENV['TEXFORMATS'] = str(BUILD) + ':'


def run(args, logname):
    result = subprocess.run(args, cwd=BUILD, env=ENV, text=True, capture_output=True)
    (BUILD / logname).write_text(result.stdout + result.stderr)
    if result.returncode:
        raise RuntimeError(f'{args[0]} failed; see {BUILD / logname}\n' + (result.stdout + result.stderr)[-5000:])
    return result.stdout


def normalize_moduli(text):
    """Typeset prose formulas; preserve all source assertions and paragraphs."""
    replacements = [
        ('over **Q**', r'over **\(\mathbb Q\)**'),
        ('Let X be a geometrically integral plane curve F=0', r'Let \(X\) be a geometrically integral plane curve \(F=0\)'),
        ('points e_0,...,e_4', r'points \(e_0,\ldots,e_4\)'),
        ('homogeneous f in Q[X_0,...,X_4]', r'homogeneous \(f\in\mathbb Q[X_0,\ldots,X_4]\)'),
        ('Then Y avoids', r'Then \(Y\) avoids'),
        ('point of X in the closed hypersurface V(f)', r'point of \(X\) in the closed hypersurface \(V(f)\)'),
        ('closure Y also lies in V(f)', r'closure \(Y\) also lies in \(V(f)\)'),
        ('every f(e_j)', r'every \(f(e_j)\)'),
        ('five values f(e_j)', r'five values \(f(e_j)\)'),
        ('coefficients of f. For a fixed q,', r'coefficients of \(f\). For a fixed \(q\),'),
        ('of forms f satisfying F | f(q)', r'of forms \(f\) satisfying \(F\mid f(q)\)'),
        ('For degree n, form all monomials X^a with |a|=n. Substitute q and reduce modulo F.', r'For degree \(n\), form all monomials \(X^a\) with \(|a|=n\). Substitute \(q\) and reduce modulo \(F\).'),
        ('Its kernel W_n is the exact space of possible degree-n relations f(q)=0 on X.', r'Its kernel \(W_n\) is the exact space of possible degree-\(n\) relations \(f(q)=0\) on \(X\).'),
        ('functional f -> f(e_j) vanishes identically on W_n, no degree-n certificate exists.', r'functional \(f\mapsto f(e_j)\) vanishes identically on \(W_n\), no degree-\(n\) certificate exists.'),
        ('basis b_0,...,b_(r-1) of W_n', r'basis \(b_0,\ldots,b_{r-1}\) of \(W_n\)'),
        ('each f_t(e_j) is a nonzero polynomial in t of degree at most r-1.', r'each \(f_t(e_j)\) is a nonzero polynomial in \(t\) of degree at most \(r-1\).'),
        ('At most 5(r-1) values of t', r'At most \(5(r-1)\) values of \(t\)'),
        ('the 5(r-1)+1 integers from 0 through 5(r-1)', r'the \(5(r-1)+1\) integers from \(0\) through \(5(r-1)\)'),
        ('If Y avoids all five cusps, its homogeneous ideal contains, for each j, a form g_j with g_j(e_j) nonzero.', r'If \(Y\) avoids all five cusps, its homogeneous ideal contains, for each \(j\), a form \(g_j\) with \(g_j(e_j)\) nonzero.'),
        ('multiplying g_j by the required power of X_j', r'multiplying \(g_j\) by the required power of \(X_j\)'),
        ('a single f with all five evaluations', r'a single \(f\) with all five evaluations'),
        ('integral curve X, and hence is divisible by F', r'integral curve \(X\), and hence is divisible by \(F\)'),
        ('Put T=sum t_j and U=product t_j.', r'Put \(T=\sum_j t_j\) and \(U=\prod_j t_j\).'),
        ('The exact identity T sigma_2(t)-sigma_3(t)=0 implies sigma_2(q)=0; sigma_4(q)=0', r'The exact identity \(T\sigma_2(t)-\sigma_3(t)=0\) implies \(\sigma_2(q)=0\); \(\sigma_4(q)=0\)'),
        ('[0:i:1] maps to e_2 and [-1:0:1] maps to e_4', r'\([0:i:1]\) maps to \(e_2\) and \([-1:0:1]\) maps to \(e_4\)'),
        ('[0:-1:1] maps to e_2 and [1:-1:1] maps to e_1', r'\([0:-1:1]\) maps to \(e_2\) and \([1:-1:1]\) maps to \(e_1\)'),
        ('defined over Q(i)', r'defined over \(\mathbb Q(i)\)'),
        ('Q-rational points', r'\(\mathbb Q\)-rational points'),
        ('Define F=f(q),', r'Define \(F=f(q)\),'),
        ('let Y=V(sigma_2,sigma_4,f) in P^4.', r'let \(Y=V(\sigma_2,\sigma_4,f)\) in \(\mathbb P^4\).'),
        ('identity f(q)=F,', r'identity \(f(q)=F\),'),
        ('The point [2:3:1]', r'The point \([2:3:1]\)'),
        ('gives [2:3:1].', r'gives \([2:3:1]\).'),
        ('Over F_11, on each of the five charts X_j=1, eliminate another coordinate using f.', r'Over \(\mathbb F_{11}\), on each of the five charts \(X_j=1\), eliminate another coordinate using \(f\).'),
        ('equations sigma_2=sigma_4=0', r'equations \(\sigma_2=\sigma_4=0\)'),
        ('bases is [1].', r'bases is \([1]\).'),
        ('F_11-rational points', r'\(\mathbb F_{11}\)-rational points'),
        ('in P^3.', r'in \(\mathbb P^3\).'),
        ('also factors F over Q', r'also factors \(F\) over \(\mathbb Q\)'),
        ('birational to Y and', r'birational to \(Y\) and'),
        ('on F=0.', r'on \(F=0\).'),
        ('On P^1, the charts with coordinates t and 1/t', r'On \(\mathbb P^1\), the charts with coordinates \(t\) and \(1/t\)'),
        ('finite set S of primes and choose distinct primes p,q outside S.', r'finite set \(S\) of primes and choose distinct primes \(p,q\) outside \(S\).'),
        ('At t=p/q, neither t nor 1/t is S-integral.', r'At \(t=p/q\), neither \(t\) nor \(1/t\) is \(S\)-integral.'),
        ('same fixed S.', r'same fixed \(S\).'),
        ('at most B lies in the finite torsion group A[N], for N=lcm(1,...,B).', r'at most \(B\) lies in the finite torsion group \(A[N]\), for \(N=\operatorname{lcm}(1,\ldots,B)\).'),
    ]
    for old, new in replacements:
        if old not in text:
            raise ValueError(f'Moduli typesetting source changed: {old}')
        text = text.replace(old, new)
    return text


def to_part(text, title, anchor):
    _, body = text.split('\n', 1)
    return f'# {title} {{#{anchor}}}\n' + body


def numbered_math(match):
    math = match.group(1)
    number = re.search(r'\\tag\{([^}]+)\}', html.unescape(math))
    if not number:
        return match.group(0)
    return ('<div class="numbered-equation" style="display:grid;grid-template-columns:minmax(0,1fr) auto;'
            'align-items:center;gap:12px">' + math + '<span style="font-size:.85em;color:var(--muted)">('
            + html.escape(number.group(1)) + ')</span></div>')


def main():
    files = [HERE/'introduction.md', ROOT/'research/height_extension.md', ROOT/'research/moduli-certificates.md', HERE/'appendices.md']
    sources = [{'file':str(p.relative_to(ROOT)), 'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in files]
    intro = files[0].read_text()
    height = to_part(files[1].read_text(), 'I. Uniform reciprocal bounds and higher-rank certificates', 'reciprocal-route')
    moduli = to_part(normalize_moduli(files[2].read_text()), 'II. A finite, exact test for a proposed moduli construction', 'moduli-route')
    appendix = files[3].read_text()
    text = '\n\n'.join([intro, height, moduli, appendix])
    text = text.replace('∎', r'\(\square\)')
    text = text.replace(r'\otimes_\mathbb Z', r'\otimes_{\mathbb Z}')
    text = text.replace(r'B_{\rm CM}', r'B_{\mathrm{CM}}')
    # Typography only: use TeX-compatible punctuation throughout prose.
    text = text.replace('\u2011', '-').replace('–', '--').replace('—', '---')
    (BUILD/'complete.md').write_text(text)
    reader = 'markdown+tex_math_single_backslash+tex_math_double_backslash+raw_tex+autolink_bare_uris'
    latex_text = re.sub(r'(?m)^# (I\.|II\.|Appendix)', r'\\clearpage\n\n# \1', text)
    latex_text = re.sub(r'(?m)^(\*\*(?:Theorem|Corollary|Proof)\b)', r'\\Needspace{5\\baselineskip}\n\n\1', latex_text)
    latex_text = latex_text.replace('## 5. Why a geometric atlas', '\\Needspace{9\\baselineskip}\n\n## 5. Why a geometric atlas')
    latex_text = latex_text.replace('# Appendix B.', '\\begingroup\n\\setlength{\\parskip}{0.3em}\n\\setlength{\\abovedisplayskip}{0.45em}\n\\setlength{\\belowdisplayskip}{0.45em}\n\n# Appendix B.')
    latex_text += '\n\n\\endgroup\n'
    (BUILD/'pdf.md').write_text(latex_text)
    run(['pandoc','pdf.md','--from='+reader,'--to=latex','--wrap=none','--output=notes.tex'], 'pandoc-pdf.log')

    preamble_path = HERE/'preamble.tex'
    preamble = (preamble_path if preamble_path.exists() else PREVIOUS/'preamble.tex').read_text()
    preamble = preamble.replace('\\usepackage{amsmath,mathtools}', '\\usepackage{amsmath,amssymb}')
    preamble = preamble.replace('Finite coverage and arithmetic isolation', 'Effective height certificates')
    preamble = preamble.replace('Complete proofs of finite capacity, local isolation, fair scheduling and conditional geometricity', 'Complete reciprocal-height, rank-two CM, Gram-matrix and finite moduli proofs')
    preamble = preamble.replace('Finite coverage \\& arithmetic isolation', 'Effective height certificates')
    preamble = preamble.replace('PROOF NOTES', 'COMPLETE PROOFS')
    preamble = preamble.replace('\\setlength{\\emergencystretch}{2.5em}', '\\setlength{\\emergencystretch}{3em}')
    (HERE/'preamble.tex').write_text(preamble)
    master = preamble + '\n\\begin{document}\n\\kicker{Crest Root / reciprocal pursuit}\n\\vspace{0.75em}\n\\input{notes.tex}\n\\end{document}\n'
    (BUILD/'proof.tex').write_text(master)
    if not (BUILD/'xelatex.fmt').exists():
        if (PREVIOUS/'build/xelatex.fmt').exists():
            shutil.copy2(PREVIOUS/'build/xelatex.fmt', BUILD/'xelatex.fmt')
        else:
            run(['xetex','-ini','-etex','-interaction=nonstopmode','-halt-on-error','-jobname=xelatex','xelatex.ini'], 'format-build.log')
    for n in range(1,4):
        run(['xelatex','-interaction=nonstopmode','-halt-on-error','-file-line-error','proof.tex'], f'latex-pass-{n}.log')
    shutil.copy2(BUILD/'proof.pdf', WEB/'proof.pdf')

    run(['pandoc','complete.md','--from='+reader,'--to=html5','--mathml','--wrap=none','--output=proof-body.html'], 'pandoc-html.log')
    body = (BUILD/'proof-body.html').read_text()
    body = re.sub(r'<p>(<math display="block".*?</math>)</p>', numbered_math, body, flags=re.S)
    page = '''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Effective height certificates | Crest Root</title>
<meta name="description" content="Complete proofs of reciprocal rank-one and CM rank-two height bounds, exact higher-rank certificates, and a finite moduli construction test.">
<link rel="stylesheet" href="style.css"></head><body>
<a class="skip" href="#proof">Skip to the complete proofs</a>
<header class="mast"><a class="brand" href="index.html">Crest <i>Root</i></a><nav aria-label="Proof navigation"><a href="index.html">Illustrated chapter</a><a href="#reciprocal-route">Height bounds</a><a href="#moduli-route">Moduli route</a><a href="proof.pdf">Download PDF</a></nav></header>
<main id="proof" class="proof-page"><p class="eyebrow">Reciprocal pursuit / complete proofs</p>
''' + body + '''
</main><footer class="footer-note">Native MathML, with no external equation-rendering service. The PDF and this edition are generated from the same complete mathematical text. <a href="index.html">Return to the illustrated chapter.</a></footer></body></html>
'''
    (WEB/'proof.html').write_text(page)
    log = (BUILD/'proof.log').read_text(errors='replace')
    warnings = [line for line in log.splitlines() if any(term in line for term in ['Overfull', 'Missing character', 'LaTeX Warning'])]
    html_warnings = (BUILD/'pandoc-html.log').read_text().splitlines()
    report = {
        'sources':sources,
        'outputs':{name:hashlib.sha256((WEB/name).read_bytes()).hexdigest() for name in ['proof.pdf','proof.html']},
        'pdf_warnings':warnings, 'html_warnings':html_warnings,
        'mathml_elements':page.count('<math '),
        'equation_numbers':page.count('class="numbered-equation"'),
        'complete_research_notes':True,
        'source_transforms':['part titles and navigation anchors','typesetting of prose formulas in moduli note','equivalent TeX grouping and upright CM subscript','bare source URLs made clickable','proof-ending squares','punctuation normalization','page breaks and orphan prevention'],
        'renderers':{'pdf':'XeLaTeX / Latin Modern Math','html':'Pandoc native MathML; no CDN'},
        'scope':'Restricted height and certificate theorems; no arbitrary-curve termination theorem or new Q(zeta24) point census asserted.'
    }
    (HERE/'build-report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__ == '__main__':
    main()
