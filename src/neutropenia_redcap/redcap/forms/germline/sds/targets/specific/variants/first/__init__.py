from neutropenia_redcap.redcap.forms.germline.sds.targets.specific import (
    Target,
    TargetCollection,
)

FirstAlleleTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=0, gene="SBDS", attributes=frozenset({"c.258+2T>C"})
            ),
            Target(
                radio_button_value=3,
                gene="SBDS",
                attributes=frozenset({"c.258+2T>C", "Homozygous"}),
            ),
            Target(
                radio_button_value=1,
                gene="SBDS",
                attributes=frozenset({"c.183_184TA>CT"}),
            ),
            Target(
                radio_button_value=4,
                gene="DNAJC21",
                attributes=frozenset({"c.983+1G>A"}),
            ),
            Target(
                radio_button_value=5,
                gene="EFL1",
                attributes=frozenset({"c2305A>G"}),
            ),
            Target(
                radio_button_value=6,
                gene="EFL1",
                attributes=frozenset({"Deletion", "15q25.2", "(82422596_82456360)"}),
            ),
            Target(
                radio_button_value=7,
                gene="SRP54",
                attributes=frozenset({"c572C>G"}),
            ),
            Target(
                radio_button_value=8,
                gene="SRP54",
                attributes=frozenset({"c676AG>A"}),
            ),
            Target(
                radio_button_value=9,
                gene="SRP54",
                attributes=frozenset({"c349_351del"}),
            ),
            Target(
                radio_button_value=10,
                gene="SAMD9L",
                attributes=frozenset({"c2606T>C"}),
            ),
        }
    )
)

FirstProteinTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=0,
                gene="SBDS",
                attributes=frozenset({"IVS+2", "T>C"}),
            ),
            Target(
                radio_button_value=3,
                gene="SBDS",
                attributes=frozenset({"Homozygous", "T>C", "IVS+2"}),
            ),
            Target(
                radio_button_value=1,
                gene="SBDS",
                attributes=frozenset({"Lys26Term"}),
            ),
            Target(
                radio_button_value=4,
                gene="DNAJC21",
                attributes=frozenset({"IVS7", "splice", "donor", "+1"}),
            ),
            Target(
                radio_button_value=5,
                gene="EFL1",
                attributes=frozenset({"Thr1068Ala"}),
            ),
            Target(
                radio_button_value=6,
                gene="EFL1",
                attributes=frozenset({"deletion", "15q25.2", "(82422596_82456360)"}),
            ),
            Target(
                radio_button_value=7,
                gene="SRP54",
                attributes=frozenset({"Thr191Arg"}),
            ),
            Target(
                radio_button_value=8,
                gene="SRP54",
                attributes=frozenset({"p.Gly226Arg"}),
            ),
            Target(
                radio_button_value=9,
                gene="SRP54",
                attributes=frozenset({"Thr117del"}),
            ),
            Target(
                radio_button_value=10,
                gene="SAMD9L",
                attributes=frozenset({"p.Phe869Ser"}),
            ),
        }
    )
)


FirstAlleleSecondGeneTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1, gene="TP53", attributes=frozenset({"c.151del"})
            ),
            Target(
                radio_button_value=3, gene="TP53", attributes=frozenset({"c.524G>A"})
            ),
            Target(
                radio_button_value=4, gene="TP53", attributes=frozenset({"c.537T>A"})
            ),
            Target(
                radio_button_value=5, gene="TP53", attributes=frozenset({"c.673-2A>G"})
            ),
            Target(
                radio_button_value=6, gene="TP53", attributes=frozenset({"c.743G>A"})
            ),
            Target(
                radio_button_value=7, gene="TP53", attributes=frozenset({"c.773A>G"})
            ),
            Target(
                radio_button_value=8, gene="TP53", attributes=frozenset({"c.785del"})
            ),
            Target(
                radio_button_value=9, gene="TP53", attributes=frozenset({"c.814G>A"})
            ),
            Target(
                radio_button_value=11, gene="TP53", attributes=frozenset({"c.1873C>T"})
            ),
        }
    )
)

FirstProteinSecondGeneTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1, gene="TP53", attributes=frozenset({"p.Arg175His"})
            ),
            Target(
                radio_button_value=3, gene="TP53", attributes=frozenset({"p.E258G"})
            ),
            Target(
                radio_button_value=4, gene="TP53", attributes=frozenset({"p.E51Nfs*72"})
            ),
            Target(
                radio_button_value=5, gene="TP53", attributes=frozenset({"p.H179Q"})
            ),
            Target(
                radio_button_value=6, gene="TP53", attributes=frozenset({"p.R248Q"})
            ),
        }
    )
)

FirstAlleleThirdGeneTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1, gene="TP53", attributes=frozenset({"c.151del"})
            ),
            Target(
                radio_button_value=3, gene="TP53", attributes=frozenset({"c.534G>A"})
            ),
            Target(
                radio_button_value=4, gene="TP53", attributes=frozenset({"c.537T>A"})
            ),
            Target(
                radio_button_value=5, gene="TP53", attributes=frozenset({"c.673-2A>G"})
            ),
            Target(
                radio_button_value=6, gene="TP53", attributes=frozenset({"c.743G>A"})
            ),
            Target(
                radio_button_value=7, gene="TP53", attributes=frozenset({"c.773A>G"})
            ),
            Target(
                radio_button_value=8, gene="TP53", attributes=frozenset({"c.785del"})
            ),
            Target(
                radio_button_value=9, gene="TP53", attributes=frozenset({"c.814G>A"})
            ),
            Target(
                radio_button_value=11, gene="TP53", attributes=frozenset({"c.1873C>T"})
            ),
        }
    )
)
FirstProteinThirdGeneTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1, gene="TP53", attributes=frozenset({"p.Arg175His"})
            ),
            Target(
                radio_button_value=3, gene="TP53", attributes=frozenset({"p.E258G"})
            ),
            Target(
                radio_button_value=4, gene="TP53", attributes=frozenset({"p.E51Nfs*72"})
            ),
            Target(
                radio_button_value=5, gene="TP53", attributes=frozenset({"p.H179Q"})
            ),
            Target(
                radio_button_value=6, gene="TP53", attributes=frozenset({"p.R248Q"})
            ),
        }
    )
)
