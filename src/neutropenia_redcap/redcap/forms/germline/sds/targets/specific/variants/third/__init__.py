from neutropenia_redcap.redcap.forms.germline.sds.targets.specific import (
    Target,
    TargetCollection,
)

ThirdAlleleTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1,
                gene="SBDS",
                attributes=frozenset({"c.183_184TA>CT"}),
            ),
        }
    )
)

ThirdProteinTargets = TargetCollection(
    targets=frozenset(
        {
            Target(
                radio_button_value=1, gene="SBDS", attributes=frozenset({"Lys62Term"})
            ),
        }
    )
)

ThirdAlleleSecondGeneTargets = TargetCollection(targets=frozenset({}))


ThirdProteinSecondGeneTargets = TargetCollection(targets=frozenset({}))

ThirdAlleleThirdGeneTargets = TargetCollection(targets=frozenset({}))


ThirdProteinThirdGeneTargets = TargetCollection(targets=frozenset({}))
