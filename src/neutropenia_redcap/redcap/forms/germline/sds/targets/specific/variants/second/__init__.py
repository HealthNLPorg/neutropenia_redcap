from neutropenia_redcap.redcap.forms.germline.sds.targets.specific import (
    Target,
    TargetCollection,
)

SecondAlleleTargets = TargetCollection(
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
                radio_button_value=35,
                gene="SBDS",
                attributes=frozenset({"c.183_184TA>CT", "c.258+2T>C"}),
            ),
            Target(
                radio_button_value=11, gene="SBDS", attributes=frozenset({"c.3G>A"})
            ),
            Target(
                radio_button_value=12, gene="SBDS", attributes=frozenset({"c.18delC"})
            ),
            Target(
                radio_button_value=13, gene="SBDS", attributes=frozenset({"c.25C>T"})
            ),
            Target(
                radio_button_value=14, gene="SBDS", attributes=frozenset({"c.41A>G"})
            ),
            Target(
                radio_button_value=15, gene="SBDS", attributes=frozenset({"c.107delT"})
            ),
            Target(
                radio_button_value=16, gene="SBDS", attributes=frozenset({"c.120delG"})
            ),
            Target(
                radio_button_value=17, gene="SBDS", attributes=frozenset({"c.123delC"})
            ),
            Target(
                radio_button_value=18, gene="SBDS", attributes=frozenset({"c.169T>C"})
            ),
            Target(
                radio_button_value=19, gene="SBDS", attributes=frozenset({"c.170T>C"})
            ),
            Target(
                radio_button_value=20, gene="SBDS", attributes=frozenset({"c.184A>T"})
            ),
            Target(
                radio_button_value=21, gene="SBDS", attributes=frozenset({"c.250T>C"})
            ),
            Target(
                radio_button_value=22, gene="SBDS", attributes=frozenset({"c.258+1G>C"})
            ),
            Target(
                radio_button_value=23, gene="SBDS", attributes=frozenset({"c.259-2A>G"})
            ),
            Target(
                radio_button_value=24, gene="SBDS", attributes=frozenset({"c.355T>C"})
            ),
            Target(
                radio_button_value=25,
                gene="SBDS",
                attributes=frozenset({"c.452_453dupAA"}),
            ),
            Target(
                radio_button_value=26, gene="SBDS", attributes=frozenset({"c.458A>G"})
            ),
            Target(
                radio_button_value=27, gene="SBDS", attributes=frozenset({"c.460-1G>A"})
            ),
            Target(
                radio_button_value=28, gene="SBDS", attributes=frozenset({"c.505C>T"})
            ),
            Target(
                radio_button_value=29, gene="SBDS", attributes=frozenset({"c.523delC"})
            ),
            Target(
                radio_button_value=34, gene="SBDS", attributes=frozenset({"c.523C>T"})
            ),
            Target(
                radio_button_value=30, gene="SBDS", attributes=frozenset({"c.641C>T"})
            ),
            Target(
                radio_button_value=31, gene="SBDS", attributes=frozenset({"c.652C>T"})
            ),
            Target(
                radio_button_value=32, gene="SBDS", attributes=frozenset({"c.653G>A"})
            ),
            Target(
                radio_button_value=33, gene="SBDS", attributes=frozenset({"c.664G>C"})
            ),
            Target(
                radio_button_value=4,
                gene="DNAJC21",
                attributes=frozenset({"c.983+1G>A"}),
            ),
            Target(
                radio_button_value=5, gene="EFL1", attributes=frozenset({"c.3205A>G"})
            ),
            Target(
                radio_button_value=6,
                gene="EFL1",
                attributes=frozenset({"Deletion", "15q25.2", "(82422596_82456360)"}),
            ),
            Target(
                radio_button_value=7, gene="SRP54", attributes=frozenset({"c.572C>G"})
            ),
            Target(
                radio_button_value=8, gene="SRP54", attributes=frozenset({"c.676 G>A"})
            ),
            Target(
                radio_button_value=9,
                gene="SRP54",
                attributes=frozenset({"c.349_351del"}),
            ),
            Target(
                radio_button_value=10,
                gene="SAMD9L",
                attributes=frozenset({"c.2606T>C"}),
            ),
        }
    )
)

SecondProteinTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1, gene="SBDS", attributes=frozenset({"IVS+2 T>C"})
            ),
            Target(
                radio_button_value=3,
                gene="SBDS",
                attributes=frozenset({"Homozygous IVS2+2 T>C"}),
            ),
            Target(
                radio_button_value=4, gene="SBDS", attributes=frozenset({"Lys62Term"})
            ),
            Target(
                radio_button_value=36,
                gene="SBDS",
                attributes=frozenset({"Lys62Term AND IVS2+2 T>C"}),
            ),
            Target(
                radio_button_value=5, gene="SBDS", attributes=frozenset({"Arg169Cys"})
            ),
            Target(
                radio_button_value=6,
                gene="SBDS",
                attributes=frozenset({"Arg175GlyfsX12"}),
            ),
            Target(
                radio_button_value=7, gene="SBDS", attributes=frozenset({"Arg175Trp"})
            ),
            Target(
                radio_button_value=8, gene="SBDS", attributes=frozenset({"Arg218Gln"})
            ),
            Target(
                radio_button_value=9, gene="SBDS", attributes=frozenset({"Arg218Term"})
            ),
            Target(
                radio_button_value=10, gene="SBDS", attributes=frozenset({"Asn14Ser"})
            ),
            Target(
                radio_button_value=11, gene="SBDS", attributes=frozenset({"Cys84Arg"})
            ),
            Target(
                radio_button_value=35, gene="SBDS", attributes=frozenset({"Cys119Arg"})
            ),
            Target(
                radio_button_value=12,
                gene="SBDS",
                attributes=frozenset({"deletion chr7:66,448,591-66,463,734"}),
            ),
            Target(
                radio_button_value=13,
                gene="SBDS",
                attributes=frozenset({"deletion chr7:66,450,964-66,454,945"}),
            ),
            Target(
                radio_button_value=14,
                gene="SBDS",
                attributes=frozenset({"deletion 7q11.21q11.22"}),
            ),
            Target(
                radio_button_value=15, gene="SBDS", attributes=frozenset({"Gln153Arg"})
            ),
            Target(
                radio_button_value=16, gene="SBDS", attributes=frozenset({"Gln9Term"})
            ),
            Target(
                radio_button_value=17, gene="SBDS", attributes=frozenset({"Glu222Gln"})
            ),
            Target(
                radio_button_value=18,
                gene="SBDS",
                attributes=frozenset({"IVS2 splice donor +1 (IVS2+1G>C)"}),
            ),
            Target(
                radio_button_value=19,
                gene="SBDS",
                attributes=frozenset({"IVS2 splice acceptor-2 (IVS2-2A>G)"}),
            ),
            Target(
                radio_button_value=20,
                gene="SBDS",
                attributes=frozenset({"IVS3 splice acceptor-1 (IVS3-1G>A)"}),
            ),
            Target(
                radio_button_value=21, gene="SBDS", attributes=frozenset({"Met1Ile"})
            ),
            Target(
                radio_button_value=22, gene="SBDS", attributes=frozenset({"Phe57Leu"})
            ),
            Target(
                radio_button_value=23, gene="SBDS", attributes=frozenset({"Phe57Ser"})
            ),
            Target(
                radio_button_value=24, gene="SBDS", attributes=frozenset({"Pro214Leu"})
            ),
            Target(
                radio_button_value=25,
                gene="SBDS",
                attributes=frozenset({"Ser41AlafsX18"}),
            ),
            Target(
                radio_button_value=26,
                gene="SBDS",
                attributes=frozenset({"Thr7ProfsX6"}),
            ),
            Target(
                radio_button_value=27,
                gene="SBDS",
                attributes=frozenset({"Val36AlafsX23"}),
            ),
            Target(
                radio_button_value=28,
                gene="DNAJC21",
                attributes=frozenset({"IVS7 splice donor +1"}),
            ),
            Target(
                radio_button_value=29, gene="EFL1", attributes=frozenset({"Thr1069Ala"})
            ),
            Target(
                radio_button_value=30,
                gene="EFL1",
                attributes=frozenset({"deletion 15q25.2 (82422596_82456360)"}),
            ),
            Target(
                radio_button_value=31, gene="SRP54", attributes=frozenset({"Thr191Arg"})
            ),
            Target(
                radio_button_value=32, gene="SRP54", attributes=frozenset({"Thr117del"})
            ),
            Target(
                radio_button_value=34,
                gene="SAMD9L",
                attributes=frozenset({"p.Phe869Ser"}),
            ),
        }
    )
)
SecondAlleleSecondGeneTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1,
                gene="TP53",
                attributes=frozenset({"c.151del"}),
            ),
            Target(
                radio_button_value=3,
                gene="TP53",
                attributes=frozenset({"c.524G>A"}),
            ),
            Target(
                radio_button_value=4,
                gene="TP53",
                attributes=frozenset({"c.537T>A"}),
            ),
            Target(
                radio_button_value=5,
                gene="TP53",
                attributes=frozenset({"c.673-2A>G"}),
            ),
            Target(
                radio_button_value=6,
                gene="TP53",
                attributes=frozenset({"c.743G>A"}),
            ),
            Target(
                radio_button_value=7,
                gene="TP53",
                attributes=frozenset({"c.773A>G"}),
            ),
            Target(
                radio_button_value=8,
                gene="TP53",
                attributes=frozenset({"c.785del"}),
            ),
            Target(
                radio_button_value=9,
                gene="TP53",
                attributes=frozenset({"c.814G>A"}),
            ),
            Target(
                radio_button_value=11,
                gene="TP53",
                attributes=frozenset({"c.1873C>T"}),
            ),
        }
    )
)

SecondProteinSecondGeneTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1,
                gene="TP53",
                attributes=frozenset({"p.Arg175His"}),
            ),
            Target(
                radio_button_value=3,
                gene="TP53",
                attributes=frozenset({"p.E258G"}),
            ),
            Target(
                radio_button_value=4,
                gene="TP53",
                attributes=frozenset({"p.E51Nfs*72"}),
            ),
            Target(
                radio_button_value=5,
                gene="TP53",
                attributes=frozenset({"p.H179Q"}),
            ),
            Target(
                radio_button_value=6,
                gene="TP53",
                attributes=frozenset({"p.R248Q"}),
            ),
        }
    )
)

SecondAlleleThirdGeneTargets = TargetCollection(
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


SecondProteinThirdGeneTargets = TargetCollection(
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
