# Round 58: published best C for n^2 + n + A (A > 0), by digits of A

Gathered 4 Dec 2026 by a research agent (Opus), checked by me where marked. Scale: Euler's 41 = 3.3197732.
Sources: OEIS A331940 (Glickman; OEIS scale is 2x ours, halved), Jacobson MSc thesis 1995 (https://cspages.ucalgary.ca/~jacobs/PDF/mthesis.pdf; its Table 6.1 is from Fung & Williams 1990, seen only through the thesis), Jacobson & Williams 2003 Math. Comp. 72 (author copy https://cspages.ucalgary.ca/~jacobs/PDF/PrimePoly.pdf; values conditional on ERH as published).
"chk" = checks/check_constant.py (to 10^6) agrees. A values for 29 to 71 digits were rebuilt from the paper's X, A_p, B_p (the paper does not print A), checked by digit count and check_constant.py.

| digits | published C | A | source |
|---|---|---|---|
| 2 | 3.3197732 | 41 | Euler; OEIS |
| 3, 4 | none published | | |
| 5 | 3.7289570 | 55661 | OEIS; thesis |
| 6 | 4.123705 | 247757 | OEIS |
| 7 | 4.0194873 | 2640161 | thesis (FW90) |
| 8 | 4.1976665 | 94014647 | OEIS |
| 9 | 4.5247200 | 854032997 | OEIS |
| 10 | 4.6627 | 5384581877 | OEIS (correction: the agent listed 3860549081, 4.6027, but 5384581877 is a later 10-digit record in the b-file) |
| 11 | 4.8120394 | 26853927251 | OEIS |
| 12 | 4.4746374 | 143882037107 | thesis T6.6 (Lehmer table); chk 4.47584 |
| 13 | 4.8634109 | 9305398948667 | thesis T6.1 (FW90); chk |
| 14 | 4.9711959 | 27646977664127 | thesis (FW90); chk 4.97177 |
| 15 | 5.0978921 | 517165153168577 | thesis (FW90); chk 5.09996 |
| 16 | 4.9753684 | 8194810114200791 | thesis T6.2; JW03 |
| 17 | 5.0766794 | 92471345948165621 | thesis T6.2; JW03 |
| 18 | 5.2765336 | 509988364793382647 | thesis T6.2; JW03 |
| 19 | 5.3670819 | 3399714628553118047 | JW03; thesis |
| 29 | 5.07451231 | 97537216918329457138427088257 | JW03 T5.5 (prime D) |
| 30 | 5.24106505 | 100989730523088376309769000051 | JW03 T5.4 |
| 39 | 5.46609410 | 426216480187491580373064454608818271227 | JW03 T5.4 (also 5.10571428, prime D) |
| 48 | 5.37024150 | 394496703603698669267882476635215986154380148171 | JW03 T5.4 |
| 49 | 5.19553338 | (prime D) | JW03 T5.5 |
| 59 | 5.48239469 | 15172984229318644305250113732349625090666371565266424923847 | JW03 T5.4 (also 5.11311211, prime D) |
| 68 | 5.38920304 | (prime D) | JW03 T5.5 |
| 69 | 5.41351382 | (|D| 70 digits) | JW03 T5.4 |
| 70 | 5.53388912 | 1762103599631244727222460212500958264206823876231233415836049593411047 | JW03 T6.2 |
| 71 | 5.44325560 | 21719177193601578696736997815347704543821594196187847491739138831563611 | JW03 T6.2 (prime D) |

Nothing published found for 3-4, 20-28, 31-38, 40-47, 50-58, 60-67 and 72-200 digits. No later work (2004-2026) with larger sizes or higher C was found.
Negative A (not compared): best 5.65726388 (|A| 71 digits, JW03); others 5.24 to 5.49.

## Hardware or method? (4 Dec 2026, from JW03's own text and our 48-digit run)

- Their machine: the MSSU sieve, quoted at "over 4 × 10^12 candidates per second" (JW03 section 4). It tests every X in turn against the sieve primes (odd primes below 200), and primes 211 to 337 are dodged by construction (B_p). Reported output: 500 solutions dodging every odd prime up to 337 in "just over 4 days"; 40 solutions up to 353 in "almost a week". Their C values were then certified on a 296 MHz CPU: 19 seconds to 6.5 days per number, ten numbers.
- Our card, 48 digits: about 1.07 × 10^12 pairings a second (1.23 × 10^14 in 115 s), 1.35 × 10^8 survivors dodging every odd prime up to 211 (1.17 × 10^6 a second). Primes up to 83 are dodged by construction (except 5), the next 8 primes by pairing two lists of good residues, the next 16 (and 5) by masks.
- Same yardstick, "numbers of the wanted size that dodge every odd prime up to 337": ours about 0.5 a second (1.17e6 × chance of dodging the 21 primes from 223 to 337, about 4.5e-7), roughly 46,000 a day. Theirs: 125 a day as reported; about 2,000 a day if the quoted top speed held for the whole job (4e12 × density about 6e-15).
- So the raw test rate is about the same (theirs even higher on paper); the gap, roughly 20 to 400 times, comes from the method: the card never visits numbers that fail the paired primes, and every survivor is scored, not only a few hundred. Pairing two lists of good residues is itself a known kind of trick (e.g. "doubly focused enumeration" in pseudosquare searches by Bernstein and Sorenson); we found no published use of it for this problem.
- Order of magnitude only: "pairings" and MSSU "candidates" are not the same unit.

## Is the pairing method known? (4 Dec 2026, research agent, key item checked by me)

- Yes. Bernstein, "Doubly focused enumeration of locally square polynomial values", Fields Inst. Commun. 41 (2004; first version dated 31 Dec 2001), https://cr.yp.to/focus.html: lists admissible residues for factors of the modulus and joins them by CRT, calling it a well-known technique; his "doubly focused" step adds an interval-restricted two-list merge.
- Used for pseudosquares by Wooding & Williams, ANTS VII 2006 (LNCS 4076), and Sorenson, ANTS IX 2010 (arXiv 1001.3316, on a cluster).
- Closest match: Elsenhans, Klüners & Nicolae, arXiv 1803.02056 (2018), Algorithm 5 "Multifocused bit-vector sieve" (I read it in the PDF text): residue lists modulo 255255, 392863, 3065857, Cartesian product joined by CRT, then an AND of 64-bit vectors for primes 53 to 193, to find imaginary quadratic fields with no split prime up to 193. Same machinery as ours, on a CPU, for class groups, not for prime-rich polynomials.
- Jacobson & Williams' paper was received 8 Sep 1999 and revised 28 Feb 2001, before Bernstein's first version; they say the MSSU takes a fixed number of moduli and used Lehmer's construction to force primes 211/233 to p.
- Nobody found applying it to prime-rich n^2 + n + A (a negative search result, not proof). No GPU use found for these problems.
