<!-- Author: Andrew Walther. Review of the standalone build (commit 61aee625), 2026-11-28. -->

## Verification notes (added after the review)

- MUST-FIX 4 is withdrawn. Chapter 4 line 795 states "At the rank chosen by cross-validation, $K=5$, the point-exponential prior gave 0.519 against 0.655." The slide 8 card is correct; only its source comment (C4:791–836) should cite line 795. Backup 42 still needs "rank 7" in its title or fig-note.
- MUST-FIX 1 confirmed: Chapter 4 line 896 says the high group lies in the adverse direction of the training coefficient, which for Program 2 is the below-median score group. A "Score group: Low/High" legend reads the wrong way.
- Visual check of all 52 slides confirms the small Kaplan–Meier panels (slides 23, 24) and the empty right side of slides 7 and 18.

# Review: Rashid Lab deck, December 3, 2026 (Part III standalone)

Deck: `multiomicsGEP/presentation/2026-12-03-walther-lab-meeting/rashid_lab_talk.qmd` (843 lines), 34 main slides + 18 backups, all 52 screenshots viewed.
Sources checked: OUTLINE.md standalone rules; 2026-11-28 slide map (all three rounds of author decisions); Chapter 4 at `paper/prelim/project3-ssbmf.qmd` (last commit 2026-11-15); progress book 2026-11-20 (the only chapter dated 11-20 or later); SIM5 `cell_summary.csv`; `prelim-slides/tools/make_part3_saved_exhibits.R`.

## Top issues (fix before the talk)

| # | Class | Slide (qmd line) | Issue | Fix |
|---|---|---|---|---|
| 1 | MUST-FIX | 24 (L435); also backup 49 (L784–787) | The KM legend reads "Score group (series median): Low / High". Chapter 4 (L896, L921 caption) says the "high" group is the **adverse** direction, which for Program 2 means *below-median* scores. A viewer will read "High score → worse survival", the opposite of the protective association the talk claims. | Relabel the legend in the redraw: "Risk group: High = below-median Program 2 score". Quick fix until then: add `<p class="fig-note">"High" is the higher-risk half: below-median Program 2 score.</p>` under the image. On backup 49, state that "High" follows each program's adverse direction. |
| 2 | MUST-FIX | 23 (L421), 24 (L435); backups 45 (L740), 49 (L784) | The KM exhibits are portrait PNG conversions of the chapter PDFs (1300×1320 and 1560×1584). On the slide they span about 700 px of a 1920-px width. Tick labels and at-risk numbers are about 11–13 px, which the room cannot read. The left and right thirds of the slide are empty. Backup 49 has no Program 4 / Program 5 headings at all. | Redraw the KM figures landscape (one row of five, or 3+2) at slide size, with text ≥20 px. The data come from saved scores; the current script only converts PDFs. Add "Program 4" and "Program 5" column headings on backup 49. |
| 3 | MUST-FIX | Backup 48 (L772) | The submitted K=7 panels are labeled "Strong survival" and "Realistic survival". In the chapter, "realistic" means oracle C 0.73–0.74 and "strong" means 0.94–0.96 (C4:146, C4:717). This deck calls those settings **Moderate** and **Very strong**, and uses "Realistic survival" for the 0.69 setting. The label is wrong under the deck's own naming. "Joint, weight 5" is also never explained. | Relabel the panels "Very strong (true-risk C 0.94–0.96)" and "Moderate (true-risk C 0.73–0.74)". Add a fig-note: "Weight 5: a fixed w_S = 5 fit in the submitted run." |
| 4 | MUST-FIX | 8 (L173, comment L183); backup 42 (L708) | The card says "At the five-program rank, concordance was 0.519 with the nonnegative prior and 0.655 with the signed prior." The value **0.519 is not in Chapter 4**. It appears only in progress book 2026-11-13:89, which predates submission and falls outside rule 14 (only Ch4 or PB ≥ 11-20). The source comment cites C4 791–836, but those lines hold the **rank-7** table (point-Laplace 0.658, point-exponential 0.573–0.635). Backup 42 shows that rank-7 table without saying "rank 7", so the main slide and its backup disagree. PB 11-20 item 3 also uses the rank-7 numbers. | Option A (Chapter-sourced): change the card to "Training cross-validation at rank 7: nonnegative (point-exponential) priors 0.573–0.635 against 0.658 for point-Laplace", and title backup 42 "…at rank 7". Option B: keep 0.519 / 0.655, cite PB 11-13 in the comment, and ask Andrew whether a pre-submission PB number is acceptable. Either way, add "rank 7" to backup 42. |
| 5 | MUST-FIX | Backup 43 (L718–726) | The coverage counts (6/30, 0/30) come from a "November 4 study, as cited in the overnight build report". They are not in Chapter 4 or the 11-20 progress book, and the comment gives no results-file path. This breaks the "no invented numbers / every number traces to a file" rule. The table's "Genes 50 vs 2,000" rows are also unexplained. | Trace the counts to a results CSV and put its path in the comment, or drop the backup. |
| 6 | MUST-FIX | 18 (L347) | The table never says what its numbers are. Nothing on the slide reads "calibration slope", and the shares (0.25/1/5%) differ from the near-threshold study the audience just saw (0.05–0.2%). | Column headers: "Median calibration slope, joint (w_S=1)" / "two-step". Add a fig-note: "Slope 1 = calibrated; >1 = risk scores spread too little. Fixed-weight simulation, separate from the near-threshold study." |

## A. Map adherence and timing

- All 33 map slides are present in order, with the second-round changes applied:
  - the K=7 simulation moved to backup 48;
  - the new Program 2 median-KM slide is at 24, after the cutpoint KM;
  - the new enrichment heatmap is at 25, before Program 2;
  - the biology detail went to backups 50–52;
  - the landscape loading heatmap is at 27.
- The 34 note timings sum to 34.5 min. Every running total is correct (script-checked).
- **Departure, SHOULD-FIX:** the map's slide-14 script says "Realistic survival is closest to the 0.63–0.66 concordance of real fits" (PB 11-20 says the same). The deck's notes (L294) drop that sentence. It is the bridge that lets the take-home say "the gains need stronger survival than PDAC has". Restore it in the notes and on slide 29.
- Departure, justified: the slide-21 notes omit the map's "8/27 advantage does not hold". This follows the no-history rule and decision 14.
- Titles of slides 10, 11 and 13 are shortened from the map. That is fine.
- **Timing, SHOULD-FIX (judgment):** 34.5 min was targeted as about 33 + 1.5 (map L13). In a 45-minute slot that leaves about 10 min of discussion, and lab meetings usually run over on methods. Candidates to move to backup:
  - slide 11, coordinate ascent: −1.25 min;
  - slide 18, calibration (already in limitations and next steps): −0.75 min;
  - slide 27, loading heatmap, which repeats slide 26 for Program 2: −0.75 min.
  - Together these reach about 31.75 min.

## B. Accuracy

Verified against the source:

| Slides | Values checked | Source |
|---|---|---|
| 3 | 13.7% | LR:478 |
| 13 | 0.649–0.666; one-SE rule; 0.635 log-likelihood range | C4:294, C4:785 |
| 15–17 | 0.017/0.030/0.077/0.112; 29 of 30; recoveries 0v0, 0v0, 3v0, 4v0; 0.1% row 8v8, 9v8, 10v8, 10v8 | SIM5 `cell_summary.csv` |
| 14 | HR and true-C table | PB 11-20 |
| 18 | 1.45/2.16/3.23 vs 1.16/1.10/0.96 | C4:229, 243–245 |
| 19 | 273 patients, 139 deaths, 616/568/47 | C4:170, 651 |
| 20 | 10⁻⁶; 0.99999; 0.12 | C4:292, 882 |
| 21 / 40 | 0.630/0.631; −0.001 (−0.010, 0.008); per-cohort values | C4:298–316 |
| 22 | 0.614/0.619/0.599 and paired intervals | C4:350, 365–367 |
| 23 | 0.618 SD, 59/273, 128/616, HR in four series | C4:375 |
| 26, 28, 50, 51 | β −0.372; NES values; ρ −0.68; HR table (PACA-AU RNA-seq upper limit 0.998) | C4:389, 422–431, 449, 905–911 |
| 31, 32 | 0.591/0.545/0.531/0.536; −0.060/−0.055; 29–97% | C4:473–482 |
| 39 | 0.660/0.656 | C4:283–284 |

No K=7 result is presented as current. The external C is never framed as a joint win; slide 21's title says "similarly". The methylation claims are scoped. "w_S=1 barely moves loadings" is stated correctly on slide 20.

Issues found:

- **Slide 31, 0.591 vs 0.582 distinction (SHOULD-FIX).**
  - Problem: the slide shows only 0.591 with "Converged 3/6". The 0.582 restarted value appears only in the spoken notes (L547), and the notes never tie the methylation-alone range 0.50–0.55 to 0.582 (C4:455).
  - "Difference (SE)" does not say what it is a difference from.
  - Fix: header "Joint − expression (SE)" and "Fits converged (full + 5 folds)". Add this fig-note:
    `<p class="fig-note">Three of six expression fits reached 300 sweeps; restarted to convergence, expression C was 0.582, against 0.50–0.55 for methylation alone across 10,000 CpGs to all sites. Descriptive: CpG screening and imputation used all 144 patients.</p>`
- **Slide 29 take-home (SHOULD-FIX, borderline overclaim).**
  - "Mean external concordance was 0.630 versus 0.631" does not say which fit is which.
  - "Program 2 had a protective association in all five series" holds for point estimates only; three of five intervals exclude one (C4:896).
  - Replacement PDAC card: "Joint 0.630, two-step 0.631 (paired difference −0.001, −0.010 to 0.008); loadings correlate > 0.99999. Program 2 HR below one in all five series, intervals excluding one in three."
  - Replacement simulation card: "At the smallest share, recovery was 3/10 and 4/10 vs 0/10 at strong and very strong survival; none in the realistic setting (true C 0.69), the one closest to PDAC."
- **Slide 16 notes, recovery rule (L322), SHOULD-FIX.** The phrase "1.96 standard errors or posterior standard deviations" does not say which applies to which fit. Write "1.96 Cox standard errors (two-step) or posterior SDs (joint)".
- **Slide 17 title, NIT.** Add "in simulation" so it does not read against slide 20: "In simulation, supervision moves the fitted loadings toward the faint program as survival strengthens".
- **Comment L626, NIT.** "December overnight acknowledgements" has the wrong month; the overnight draft was November 28.

## C. Format vs SUDDEN

These match SUDDEN:

- title slide layout and venue line;
- Outline `agenda-rows` with Background / Methods / Simulation Results / Application / Discussion;
- footer text and `data-footer-part` labels;
- cards and `big-stat`, and the `take-home` box with a two-card row;
- the two-column Limitations / Next steps;
- the "Thank you!" columns, "Questions welcome" and contact line, with no Q&A slide;
- "Backup ·" titles with `backup-slide`;
- `[min | running]` notes and "Use when…" backup notes.

Gaps:

- **SHOULD-FIX, slide 34 Papers (L614):** "DeSurv, Young et al. (2026)". The cited Young2026 is a single-author UNC doctoral dissertation (`paper/ssbmf-refs.bib:435`). Write "DeSurv: Young (2026), UNC doctoral dissertation".
- **SHOULD-FIX, slide 34 names (L604):** SUDDEN gives full names ("Feng-Chang Lin"); this deck gives "Dr. Rashid · Dr. Liu". Use full names to match.
- **SHOULD-FIX, slide 29 vs SUDDEN take-home:** SUDDEN's take-home fills the slide (cards plus two bullets). Here the bottom 45% is empty. Add two bullets:
  - "Gains appeared only where survival was stronger than in the PDAC data";
  - "Next: a weight that moves the loadings while keeping calibration".
- **NIT, slide 33 title:** SUDDEN uses a claim title ("Key assumptions remain, and the next step is…"). Suggested: "One generator and weak PDAC survival limit these results; the next step is a weight that moves the loadings".
- **NIT, menu titles:** SUDDEN sets `data-menu-title` on every slide (short menu names, "B: …" for backups). Here only the title slide has one, so the slide menu lists 50 full sentences.

There are no invented conventions.

## D. Visual (per slide)

- **2** — OK.
- **3** — Bottom 40% empty. Enlarge the cards (font 1.1em) or add the subtype schematic. The title claims subtypes "disagree" but the card only lists counts; the notes carry it. Consider "Collisson 3, Bailey 4 and Moffitt 2 classes group the same patients differently".
- **5** — "Classical-like genes" label touches the zero line (NIT).
- **6** — "Survival time and event" label overlaps the arrow in the joint panel (NIT).
- **7** — Table spans 60% of the width; the right 40% and bottom 25% are empty. Set the table to full width.
- **8** — Bottom half empty.
- **9** — Bottom half empty. Enlarge the equations (1.2em) or add a one-line gloss of the partial likelihood.
- **11** — Bottom half empty.
- **12** — Schematic is about 190 px tall with large top and bottom margins in the PNG. Crop the PNG or add the two screening bullets.
- **13** — Dashed one-SE threshold line is unlabeled. "Selected rank" floats 100 px above its point. The x-axis reads "Starting rank", but there is no pruning, so the fitted rank equals the chosen rank; relabel "Rank (number of programs)".
- **15** — Facet titles, ticks and legend are about 16–17 px (below 20). The y-axis says "supervised fit" while the deck says "joint" throughout; the same mismatch appears on backups 44 ("supervision", "supervised") and 46 ("Supervised program"). Relabel "joint". About 20% of the slide is unused below the legend.
- **16, 17, 21, 25, 28, 32** — Readable.
- **17** — Rotated x labels are about 18 px (borderline).
- **18** — See MUST-FIX 6. Bottom 40% empty.
- **20** — The Program 1 point sits at about 10⁻¹⁴ because its coefficient is zero. Say so in the notes, or drop P1, so nobody asks why.
- **22** — PNG table uses ASCII "-" as minus (NIT; backup 40 too).
- **23, 24** — MUST-FIX 2.
- **27** — Legend title renders as "Loading / largest lloadingl" (bars look like letters). Use "Loading ÷ max |loading|" in a plotmath expression or plain "Scaled loading". Gene labels are about 17 px.
- **29** — See above.
- **31** — Bottom 40% empty; the fig-note proposed above fills it.
- **35** — Thin compared with SUDDEN's question backup (NIT).
- **37** — Three overlapping series are indistinguishable. Say "all three shares coincide" in a fig-note (NIT).
- **41 and 52** — Both list the same Program 4 poles. Merge them (NIT).
- **45, 49** — MUST-FIX 2.
- **46** — Panel B, "Historical benchmark program", is a comparison with an earlier fit, full of NA cells. It is history on a slide and is unexplained. Crop to panel A (SHOULD-FIX).
- **47** — Three bullets on an empty slide (NIT).

## E. Prose

- **L547:** ", so we treat this as descriptive" is a comma-so join. Write "…before cross-validation. We therefore treat this comparison as descriptive."
- No sentence-initial "Because", no "whereas", no AI tool named, and no mannered phrasing found on slides or in notes.
- **Repeated post-submission flag (SHOULD-FIX).** "Postdates the submitted chapter / after submission" is spoken at L296, L308, L324, L340 and L733. Rule 14 asks the notes to flag it, but saying it four times aloud to the lab reads as history. Keep one spoken sentence on slide 15 and move the rest into `<!-- -->` comments.
- **Duplicated notes (NIT).** The slide-8 and slide-13 notes repeat nearly the same sentence about training CV and frozen external scoring (L181, L276). Keep it on 13.
- **Jargon for cancer biologists (SHOULD-FIX).**
  - **Concordance / C** is never defined. At first use (slide 8 card or slide 13 notes) add: "C is the chance the model ranks a random pair of patients in the right survival order; 0.5 is chance."
  - **"Survival share of loading precision"** carries slides 10, 20 and 38. Gloss it once on slide 10: "how much of the information fixing each gene's loading comes from survival rather than expression".
  - **"True-risk C"** on slide 14: "the C of the true simulated risk, the best any model can reach" (PB 11-20 wording).
  - **ADEX and NES** on slide 25: write them out once in a fig-note: "NES: normalized enrichment score; ADEX: aberrantly differentiated endocrine exocrine (Bailey)".
  - **"Hundreds to tens of thousands"** in the slide-14 HR column (NIT): consider "> 100" with the range in the notes.
  - **Slide 14 schematic (NIT).** It calls the planted program "Program 3". In PDAC, Program 3 is *not* survival-active, which invites confusion. Use "Planted prognostic program".
- **Slide 6 bullets (L122–123), SHOULD-FIX.** "The factorization uses expression alone" does not say which pipeline. Write "Two-step: the factorization never sees survival" and "The Cox step treats the estimated scores as known".

## F. Teaching quality

- The flow is sound: motivation (3–6) → model (7–13) → simulation (14–18) → PDAC (19–28) → take-home and extension (29–33).
- The weak point is the hinge between simulation and PDAC. The talk shows gains only at strong survival, then shows PDAC fits that match, but never says on a slide that PDAC sits at or below the "Realistic" setting, where the gains vanished. Put that sentence on slide 14 (fig-note) and slide 29 (card) so the take-home follows from the evidence.
- **Too thin:** slides 3, 8, 9 and 11, and the take-home at 29.
- **Dense but acceptable:** slides 14 and 25.
- **Take-home box:** clear, but its second clause ("nearly the same PDAC loadings") is the weaker message. A sharper single sentence: "At w_S = 1, supervision recovers a faint program only when survival is much stronger than in PDAC; on the PDAC data the joint and two-step fits find the same programs and the same external C."
