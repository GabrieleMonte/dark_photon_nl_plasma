# Earlier critique: historical context, not a new list of defects

The [December 29 critique and notebook guide](2026-12-29/CRITIQUES_AND_NOTEBOOK_GUIDE.md) reviewed commit `791afea404646b6ce4be9aabfbc6479b198e0389`. It explains the questions that motivated the later campaign. Its notebook links are pinned to that commit; later code and conclusions differ.

Gab's `99e5f3b` update subsequently addressed the per-curve FIRAS normalization, unified the linewidth exponent, qualified the clipped-model language, and implemented/reviewed the E0 energy accounting. See the [recorded update review](../campaign/Updates/99e5f3b/REVIEW.md) and Gab's [REVIEW_4](../../../review/REVIEW_4.md). Those historical criticisms must not be presented as still-unfixed defects merely because they appear in the archived guide.

The current issues are the quantified numerical/design limitations in [our summary](../../SUMMARY.md): D's thermal/timestep/spatial uncertainty, L1's staged endpoint and sampling limitations, B's time-window/integration sensitivity, and E's numerical heating. The physical and observational mapping remains conditional. The supporting small December 29 evidence is included; its original full frozen repository and the separate independent-validation project are not duplicated here.
