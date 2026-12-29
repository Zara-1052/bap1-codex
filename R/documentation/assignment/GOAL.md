# Reproduce the BAP1 investigation in R

I want to hand this work to another graduate student in the Ferguson Lab. They should be able to open a script in VS Code, understand the biological question, inspect the measurements and explain exactly how we got from those measurements to a figure or a conclusion. I want to be able to change one decision and see which results need to be regenerated.

Build a second implementation. Leave the original research record intact. Organize the new work around scientific questions, with numbered sections in the style of early-modality. You have substantial freedom to combine, split and reorder scripts. Preserve the distinctions between analyses that answer different questions.

The original investigation preserves how the discoveries unfolded. The R project should teach me how to understand them. Design a coherent reading order across the whole collection. Introduce the measurements before asking me to interpret them. Let each analysis explain why the question arose, what comparison answers it and what remains uncertain. Put the explanation next to the executable calculation so I can form my own judgment without relying on a summary.

For example, if I open the analysis of 5hmCG along active genes, I should be able to see how the genes were selected, how positions were assigned to groups, which CpGs and samples contribute, and how the plotted difference was calculated. I should be able to follow the alternative explanations and sensitivity analyses from there. Choose the actual chapters after you understand the dependencies. Keep exploratory origins and later corrections visible even when you present the work in a different order.

Cover every scientific calculation. Start with investigations, then follow dependencies and downstream calculations through shared code, reviews, verification, synthesis and figures. Include existing R, calculations embedded in other languages, sensitivity analyses, negative findings, exploratory work and superseded approaches. Keep historical errors clearly labeled and out of the recommended run order. Make corrected and original results separately traceable.

Use specialized software where it serves the work. A read aligner, file decoder, download client or HTML renderer can stay in its original language. Show in R which inputs and settings it receives, how its outputs enter the analysis and where scientific choices occur. If a helper also selects sites, assigns observations, normalizes measurements or computes a statistic, expose that calculation in R. A wrapper around opaque analysis code leaves the task unfinished.

When you establish an error in the original work, reproduce and document it. If the correction is unambiguous, run the correction separately and quantify its consequences. Bring me the scientific choices that still require judgment. Keep working on everything independent of those choices.

Deliver the complete R project inside `research/R/` so it comes home with the rest of the research folder in one transfer. Give me a short reading path through the science and a separate map from the original work to the new sections with evidence of agreement on real inputs. Tell me what remains unverified, why, and what that uncertainty means for using the result.
