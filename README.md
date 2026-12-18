# The Invisible Hand's Coordination Trap: Competition, Holdout, and the Economics of Initial Contract Design

Tohid Atashbar. Version v1.1, 6 December 2026. Not yet peer reviewed.

Archived on Zenodo: https://doi.org/10.5281/zenodo.24856107 (all versions). Version 1.1: https://doi.org/10.5281/zenodo.24894301 . Version 1.0: https://doi.org/10.5281/zenodo.24856108 .

## What this is

A paper (`paper/coordination_trap.pdf`, 52 pages, with its LaTeX source and figures) and the programs that
recompute its numbers and compare its limit theorems with simulated finite economies (`scripts/`).

## The question

A better technology arrives after incumbents hold contractual rights and have learned their private costs.
Replacing the old production needs the collective release of all incumbents, and innovative suppliers compete to
supply the new inputs. How much supplier competition is needed before voluntary replacement can finance itself?
Can a small number of release clauses written into the original contracts restore adoption, and when are they
worth their cost?

## What is in the paper

- The exact limiting adoption frontier. With `N` incumbents and `r` suppliers per category, the optimal adoption
  fraction converges to `inf_h E[(1 + D/h)_+]`, where `D` is a Gaussian financing term minus an independent
  procurement term. For uniform supplier costs the procurement term is exponential and the critical number of
  suppliers is of order `sqrt N` (Theorem 1). For supplier costs with a regular lower tail of exponent `alpha`
  the term is Weibull and the critical number is of order `N^(alpha/2)` (Theorem 7).
- The sharp constant for uniform costs. For `1 << r << sqrt N` the optimal adoption fraction is asymptotically
  `0.27479023 r / sqrt N` (Theorem 2).
- Release clauses. A vanishing share of contracts with an advance release term, of order `r^(-1/alpha)`, moves
  adoption from zero to a positive level and can restore full limiting adoption; the frontier is explicit
  (Theorems 3 and 8).
- A self-financing mechanism. Sequential reserve auctions attain the clause frontier asymptotically with no
  deficit in any realized state (Theorem 4), with a rate for uniform costs (Proposition 1).
- Costly design. The optimal number of clauses for a given cost of writing them, with a critical cost
  `(B - 1)/2` for uniform costs and a threshold that depends on the lower tail in general (Theorem 5,
  Proposition 7).
- Financing (new in version 1.1, uniform costs). Why the replacement project cannot simply borrow: borrowing
  against the project itself is already allowed (Proposition 3); the manufacturer's own gain from repricing the
  original contracts can fund the project only through escrowed funds raised against a pledgeable share of it.
  A pledgeable share `l / r` acts like a costless clause margin `l / 2` (Theorem 6), so the trap needs a share
  of order smaller than `1 / r`. In the holdout regime with a fixed cost gap `eps` the threshold is the share
  `2 eps` (Proposition 4). A cost of outside funds of order `r` or less per unit does not produce the trap
  (Proposition 5). Costly design with pledgeable income: Corollary 1.
- Two independent annexes. Annex A: a bound linking the information in prices to speculative profit. Annex B: a
  limiting procurement problem with CES technology and thin margins.

## What is known and is used as such

- That collective financing with many privately informed participants fails at the scale `sqrt N`, and the three
  regimes by the sign of the drift: Mailath and Postlewaite (1990), Hellwig (2003), Kleinberg and Yuan (2013), Xi
  and Xie (2023), Moosavi Ramezanzadeh and Awan (2026). These are not claimed.
- Stipulated damages as a contractual instrument: Aghion and Bolton (1987), Spier and Whinston (1995).
- The Weibull limit for the lowest of many costs is classical; Caserta and de Vries (2005) use it for revenue in
  large auctions.
- We did not find an earlier statement of the results listed above.

## Limits

- The model is special: incumbent costs are uniform, release is collective with a common fraction, and the
  critical regime is local (the innovative cost floor lies within order `1/sqrt N` of the boundary).
- The clause and design results hold in a stipulated class of institutions (a fixed release fee, clause holders
  who send no report, a separate replacement budget). Nothing is proved outside it.
- The financing section treats uniform supplier costs only, takes limited pledgeability as an assumption that is
  motivated by the cited literature and not derived, and for the critical regime gives an upper bound only.
- The passage from finite economies to the limiting problem in Annex B is given in outline.
- The annex bound on price informativeness holds for a single round of trading.
- Nothing here contradicts the First Welfare Theorem.

## How to check

See `scripts/README.md` for the commands and what each program prints; saved outputs are in `scripts/outputs/`.
To rebuild the paper: `pdflatex coordination_trap.tex`, three times, in `paper/`.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.2 (OpenAI) and Claude
Fable 5.2 (Anthropic), inside his own AI modeling tool, Economic Modeling Studio ("The Studio"),
https://github.com/tatashbar/Economic-Modeling-Studio, under the author's direction and step-by-step guidance;
see the section of that name in the paper. The author has read the statements of the results and followed the overall structure of the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to separate AI-assisted checks of the arguments, with corrections where needed. The author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
