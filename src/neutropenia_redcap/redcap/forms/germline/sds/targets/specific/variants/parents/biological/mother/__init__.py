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
SecondAlleleTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=0,
                gene="SBDS",
                attributes=frozenset({"c.258+2T>C"}),
            ),
            Target(
                radio_button_value=3,
                gene="SBDS",
                attributes=frozenset({"Homozygous", "c.258+2T>C"}),
            ),
            Target(
                radio_button_value=1,
                gene="SBDS",
                attributes=frozenset({"c.183_184TA>CT"}),
            ),
            Target(
                radio_button_value=11,
                gene="SBDS",
                attributes=frozenset({"c.3G>A"}),
            ),
            Target(
                radio_button_value=12,
                gene="SBDS",
                attributes=frozenset({"c.18delC"}),
            ),
            Target(
                radio_button_value=13,
                gene="SBDS",
                attributes=frozenset({"c.25C>T"}),
            ),
            Target(
                radio_button_value=14,
                gene="SBDS",
                attributes=frozenset({"c.41A>G"}),
            ),
            Target(
                radio_button_value=15,
                gene="SBDS",
                attributes=frozenset({"c.107delT"}),
            ),
            Target(
                radio_button_value=16,
                gene="SBDS",
                attributes=frozenset({"c.120delG"}),
            ),
            Target(
                radio_button_value=17,
                gene="SBDS",
                attributes=frozenset({"c.123delC"}),
            ),
            Target(
                radio_button_value=18,
                gene="SBDS",
                attributes=frozenset({"c.169T>C"}),
            ),
            Target(
                radio_button_value=19,
                gene="SBDS",
                attributes=frozenset({"c.170T>C"}),
            ),
            Target(
                radio_button_value=20,
                gene="SBDS",
                attributes=frozenset({"c.184A>T"}),
            ),
            Target(
                radio_button_value=21,
                gene="SBDS",
                attributes=frozenset({"c.250T>C"}),
            ),
            Target(
                radio_button_value=22,
                gene="SBDS",
                attributes=frozenset({"c.258+1G>C"}),
            ),
            Target(
                radio_button_value=23,
                gene="SBDS",
                attributes=frozenset({"c.259-2A>G"}),
            ),
            Target(
                radio_button_value=24,
                gene="SBDS",
                attributes=frozenset({"c.355T>C"}),
            ),
            Target(
                radio_button_value=25,
                gene="SBDS",
                attributes=frozenset({"c.452_453dupAA"}),
            ),
            Target(
                radio_button_value=26,
                gene="SBDS",
                attributes=frozenset({"c.458A>G"}),
            ),
            Target(
                radio_button_value=27,
                gene="SBDS",
                attributes=frozenset({"c.460-1G>A"}),
            ),
            Target(
                radio_button_value=28,
                gene="SBDS",
                attributes=frozenset({"c.505C>T"}),
            ),
            Target(
                radio_button_value=29,
                gene="SBDS",
                attributes=frozenset({"c.523delC"}),
            ),
            Target(
                radio_button_value=30,
                gene="SBDS",
                attributes=frozenset({"c.641C>T"}),
            ),
            Target(
                radio_button_value=31,
                gene="SBDS",
                attributes=frozenset({"c.652C>T"}),
            ),
            Target(
                radio_button_value=32,
                gene="SBDS",
                attributes=frozenset({"c.653G>A"}),
            ),
            Target(
                radio_button_value=33,
                gene="SBDS",
                attributes=frozenset({"c.664G>C"}),
            ),
            Target(
                radio_button_value=4,
                gene="DNAJC21",
                attributes=frozenset({"c.983+1G>A"}),
            ),
            Target(
                radio_button_value=5,
                gene="EFL1",
                attributes=frozenset({"c.3205A>G"}),
            ),
            Target(
                radio_button_value=6,
                gene="EFL1",
                attributes=frozenset({"Deletion", "15q25.2 (82422596_82456360)"}),
            ),
            Target(
                radio_button_value=7,
                gene="SRP54",
                attributes=frozenset({"c.572C>G"}),
            ),
            Target(
                radio_button_value=8,
                gene="SRP54",
                attributes=frozenset({"c.676G>A"}),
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
