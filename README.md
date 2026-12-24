# Two questions of Kochar and Xu on weighted sums of gamma variables

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

<!-- paper: add the Hexagon link here -->

In 2010 and 2011 S. Kochar and M. Xu compared weighted sums of random quantities and asked how far two of their
theorems reach [1, 2]. The paper in this repository, [paper.tex](paper.tex), answers both questions with no and says
what remains true.

## The setting

Take independent random quantities with the same gamma distribution, for example waiting times (exponential
variables, shape 1) or halves of squared normal variables (shape 1/2). Give them positive weights and add them up.
What happens to the sum if the weights become larger or more unequal? Two ways to compare sums occur here.

- The right spread order, also called excess wealth order. For a level p let q be the value that the sum stays below
  with probability p, and let W(p) be the mean of the amount by which the sum exceeds q (0 if it does not). In
  insurance this measures the risk beyond q. One sum is smaller than another if its W(p) is not larger at any p.
- The star order. Divide the p-quantile of the second sum by the p-quantile of the first one. The first sum is smaller
  if this quotient never falls when p grows. This compares how skewed the two sums are.

## The first question

For two summands with shape a >= 1 the right spread order holds exactly if the largest weight and the sum of the
weights are both at least as large. Is this also true for shapes a < 1?

No, for no such shape. Take the weights (s, 1) and (t, 1) with 0 < s < t < 1. Raising the smaller weight from s to t
makes W(p) smaller if p is close to 1. An example with squares of independent standard normal variables Z1, Z2: compare
Z1^2 + 4 Z2^2 with 2 Z1^2 + 4 Z2^2. At p = 0.98 the first sum has the larger W, by 0.76 percent. The numbers for
halves of these sums, divided by 1 - p:

| 1 - p | 0.5 | 0.1 | 0.05 | 0.02 | 0.01 | 0.001 |
| --- | --- | --- | --- | --- | --- | --- |
| weights 1, 4 | 2.836 | 3.357 | 3.471 | 3.572 | 3.625 | 3.735 |
| weights 2, 4 | 3.118 | 3.365 | 3.451 | 3.545 | 3.601 | 3.724 |

If the two larger weights are equal (t = 1), the order holds again. The paper gives the exact condition for two summands.

## The second question

For two summands the star order holds if the first pair of weights is obtained from the second one by making the
weights more equal without changing their sum. Is this also true for three or more summands?

No, for no number of summands from 3 on and no shape. The weights (20, 20, 1) are more equal than (30, 10, 1), but the
quotient of the quantiles first falls and then rises. For waiting times (shape 1):

| p | 0.00001 | 0.001 | 0.01 | 0.03 | 0.1 | 0.5 | 0.9 | 0.99 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| quotient | 0.9070 | 0.9018 | 0.8962 | 0.8948 | 0.8996 | 0.9469 | 1.0431 | 1.1312 |

For shapes below 1 this already follows from a theorem of Y. Yu [4].

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about ten seconds. The last line has to be CONFIRMED.
The program uses only whole numbers and fractions. It proves the first answer for shape 1/2 and five pairs of weights,
which are in [examples.json](examples.json), and the second one for shape 1 and three summands. It also checks the
inequality behind the second answer for up to 400 summands.

    python3 second_check.py

This takes about half a minute. It shares no code with the first program, works with numerical integration, and computes
the tables of the paper. Both programs run on GitHub after every change.

The programs cover examples. That the statements hold for all shapes below 1, all pairs of weights and all numbers of
summands rests on the proofs, which do not use them.

## Earlier work

- Kochar and Xu [1, 2] proved the two theorems and asked the questions. Their paper [2] also has an example which shows
  that the star order fails for three summands if one makes the reciprocals of the weights more equal instead of the
  weights.
- A remark in a later paper of the same authors [3] can be read as a positive answer to the first question. The lemma in
  front of the remark is correct, but it has an additional condition. The paper explains the difference.
- Yu [4] proved for shapes from 1 on that the distribution functions of two such sums with the same mean cross exactly
  once, and found examples with at least three crossings for every shape below 1. L. Eriksson [5] showed in December
  2026 that for these shapes there are at most 4n - 5 crossings for n summands, and that three is the largest number
  for three summands.

How the work was made is stated in the Acknowledgments of the paper.

1. S. Kochar and M. Xu, [On the right spread order of convolutions of heterogeneous exponential random
   variables](https://doi.org/10.1016/j.jmva.2009.07.001), *Journal of Multivariate Analysis* 101 (2010), 165-176.
2. S. Kochar and M. Xu, [The tail behavior of the convolutions of gamma random
   variables](https://doi.org/10.1016/j.jspi.2010.06.019), *Journal of Statistical Planning and Inference* 141 (2011),
   418-428.
3. S. Kochar and M. Xu, [Some unified results on comparing linear combinations of independent gamma random
   variables](https://doi.org/10.1017/S0269964812000071), *Probability in the Engineering and Informational Sciences* 26
   (2012), 393-404.
4. Y. Yu, [On the unique crossing conjecture of Diaconis and Perlman on convolutions of gamma random
   variables](https://arxiv.org/abs/1607.02689), *Annals of Applied Probability* 27 (2017), 3893-3910.
5. L. Eriksson, [How often can majorized gamma sums cross?](https://airr.science/papers/ARR-2026-4N0DT1N5T795YA71/),
   preprint ARR-2026-4N0DT1N5T795YA71, 24 December 2026.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper, data and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To
cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
