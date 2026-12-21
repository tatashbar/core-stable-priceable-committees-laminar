# Core-Stable Committees That Are Priceable: The Laminar Case

Tohid Atashbar. Version v1.0, 13 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25141184 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25141185 .

## What this is

A note in computational social choice (`paper/core_priceability_laminar.pdf`, with its LaTeX source
`paper/core_priceability_laminar.tex`) and the programs that check its examples and its main theorem on finite
instances and run its random searches, with their saved outputs.

- `paper/`: the note and its source.
- `code/`: Python programs and `README.md`, which describes every program.
- `code/outputs/`: the saved output of each program.

## The question

In an approval-based committee election, voters approve sets of candidates and a committee of k candidates is
chosen. The core is known to be non-empty (Becker, Greger and Peters, arXiv:2609.11912). Berker, Tewolde, Conitzer,
Guo, Heule and Xia (arXiv:2512.16895, AAAI-26) asked whether some core-stable committee is always (weakly)
priceable. The weak version is settled by combining known results; the note treats priceability in the sense of
Peters and Skowron.

## What is in the note

1. Proposition 3.1. Every core+ committee is core-stable and weakly priceable. This is an immediate consequence of
   known results (core+ is frugal Lindahl priceability, and Lindahl priceability implies weak priceability); the
   note gives a direct short proof.
2. Definition 4.1 and Lemma 4.3. A sufficient condition, q-stable PS priceability: a Peters-Skowron price system in
   which, for every losing candidate, the total over its supporters of the larger of leftover and largest single
   payment is strictly below the Hare quota q = n/k. It implies priceability and core stability (arbitrary
   positive weights), and core+ for rational weights. Lemmas 4.4 and 4.5 and Corollary 4.6: only candidates with
   support at least q matter; the case of at most one such candidate is settled. Conjecture 4.2: every profile
   with at least k approved candidates has a q-stably PS-priceable committee.
3. Theorem 5.4. If the supporter sets of the candidates form a laminar family and at least k candidates are
   approved, the Method of Equal Shares at the critical (lowest) price, with its own payments and a tie repair
   (Construction 5.3), gives a q-stably PS-priceable committee. It is therefore core-stable and priceable, its
   price system is stable, and for rational weights it is stable-priceable in the sense of Peters, Pierczyński,
   Shah and Skowron and core+ at every quota in (n/(k+1), n/k]. Corollary 5.6: on party-list profiles this is
   D'Hondt at the lowest Jefferson price, with lists of any length.
4. Lemma 6.1. If only the candidates with support at least q have laminar supporter sets, a two-phase Method of
   Equal Shares gives the condition at every price below q at which it elects exactly k candidates; whether such
   a price always exists is open.
5. Proposition 7.1. On the profile of Brill, Freeman, Janson and Lackner (Mathematical Programming 2024,
   Example 6.9) on which sequential Phragmén violates EJR, another committee is q-stably PS-priceable and
   stable-priceable at price 5/3. Proposition 7.3: a six-voter profile with k = 4 and a committee that is
   core-stable and priceable, and is elected by the Method of Equal Shares at prices below q, but is not
   q-stably PS-priceable.
6. Section 8: computational evidence (no counterexample to Conjecture 4.2 found) and open problems.

## What is known and is used as such

The core and EJR are due to Aziz, Brill, Conitzer, Elkind, Freeman and Walsh (Social Choice and Welfare 2017);
priceability, laminar instances and the equality of priceable and D'Hondt committees on party lists to Peters and
Skowron (arXiv:1911.11747); weak priceability to Munagala, Shen and Wang (WINE 2022), in the form of Berker et al.;
stable priceability, and the fact that a stable-priceable committee of size k is in the core, to Peters,
Pierczyński, Shah and Skowron (AAAI 2021); core+ and its characterization by payments to Becker, Greger and
Peters; frugal Lindahl priceability to Gölz and Yaghoubizade (arXiv:2608.27605). Laminar profiles are
voter-interval profiles, so for rational weights the existence of a core-stable committee on them already follows
from Pierczyński and Skowron (WINE 2022, arXiv:2108.01987). On party-approval profiles, where every candidate has
at least k clones, core-stable committees exist by Brill, Gölz, Peters, Schmidt-Kraepelin and Wilker (AAAI 2020),
and committees that are core-stable and priceable by Gölz and Yaghoubizade. The note adds the condition with its
lemma, the joint statement of Theorem 5.4 on laminar profiles (including capped clone sets and real weights), the
joint certificate for D'Hondt, the reduction to high-support candidates, the conditional extension, the
certificate on the profile of Brill, Freeman, Janson and Lackner, and the separating example.

## Limits

- The main theorem needs laminar supporter sets and at least k approved candidates; core+ is claimed only for
  rational weights.
- The general question (Conjecture 4.2, and the question of Berker et al. for Peters-Skowron priceability) is open;
  beyond laminar profiles the note has a conditional result (Lemma 6.1) and random searches only.
- The floating-point searches do not re-check passing committees exactly; only apparent failures of the
  floating-point linear program are re-solved exactly; the EJR checks and the counts on approval-laminar profiles
  are floating point only. The checks share the limits of AI-assisted checking. The results have not yet been peer reviewed.

## How to check

Run every command from the repository root; `code/README.md` gives the command, run time and scope of each
program. Several programs check with assertions: do not run them with `python -O`. The saved outputs are in
`code/outputs/`, with LF line endings; on Windows compare with `diff --strip-trailing-cr`.

- The small examples, exactly: `python3 -I -B code/examples_check.py` (standard library).
- Proposition 7.1, exactly: `python3 -I -B code/bfjl_example.py` (standard library; several minutes).
- Theorem 5.4, exactly: `python3 -I -B code/laminar_random_check.py 0 20000` and
  `python3 -I -B code/laminar_exhaustive.py exh 3 3 1,2,3` (standard library).
- Corollary 5.6, exactly: `python3 -I -B code/partylist_check.py` (standard library).
- The searches of Section 8 (need `numpy` and `scipy`) are described in `code/README.md`.

To build the note, run `pdflatex core_priceability_laminar.tex` three times in `paper/`. The reference list is
written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this note was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI)
and Claude Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance. The
author chose the problem, directed the work at each stage, decided which results to pursue and set the standards
of verification. Under that direction the condition, the results, the examples and the first version of the text
and programs were obtained mainly with Astra 6.2; Claude Fable 5.2 carried out the independent checks of the
proofs, reran the programs, searched for earlier work and made the corrections that came out of the checks
(credits to earlier work, hypotheses added to several statements, a smaller separating example, the known profile
of Brill, Freeman, Janson and Lackner in place of a larger example, corrected theorem numbers, and an account of
the computations limited to what the saved outputs support). The author has read the statements of the results and
followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line
verification was delegated to a second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The author is responsible for the content and for any errors. The
results have not yet been peer reviewed. See the section of that name in the note.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Text, saved outputs and documentation: CC BY 4.0. Programs: MIT License. See `LICENSE`.

## How to cite

Atashbar, T. (2026). *Core-Stable Committees That Are Priceable: The Laminar Case.* Version 1.0, 13 December 2026. https://doi.org/10.5281/zenodo.25141184 (all versions); https://github.com/tatashbar/core-stable-priceable-committees-laminar.

> This repository is part of the **experiments** I run in [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio) using different AI models. I choose each problem, propose an approach, and guide the work step by step. I follow the main reasoning and decide whether to accept it, reject it, or suggest an alternative. I generally review the text and code at a high level, looking more closely when needed. So if you ask me about a specific detail later, I'll probably need to revisit it to refresh my memory. Any errors are mine. The results have not yet been peer reviewed.
