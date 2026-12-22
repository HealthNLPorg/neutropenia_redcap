from collections.abc import Iterable

from neutropenia_redcap.utils.iter import up_to_n
from neutropenia_redcap.variants.germline.generic import GermlineGeneMention

from .generic import GermlineVariant

MINIMUM_SCNIR_GERMLINES = 1
MAXIMUM_SCNIR_GERMLINES = 3

MINIMUM_SCNIR_GERMLINE_VARIANTS = 1
MAXIMUM_SCNIR_GERMLINE_VARIANTS = 4


class SCNIRGermlineGeneMention(GermlineGeneMention):
    def to_row_fragment(self, blank: bool = False) -> Iterable[str | bool | None]:
        if GermlineVariant.total_variant_attrs is None:
            raise ValueError(
                "GermlineVariant.total_variant_attrs is None - should be a non-negative integer"
            )
        if blank:
            yield from SCNIRGermlineGeneMention.blank_row_fragment()
        # sum_germ_gene_{germline_index}
        yield self.gene
        # sum_germ_num_var_{germline_index}
        yield min(len(self.variants), MAXIMUM_SCNIR_GERMLINE_VARIANTS)
        for variant in up_to_n(
            self.variants, n=MAXIMUM_SCNIR_GERMLINE_VARIANTS, fillvalue=None
        ):
            yield from (
                variant.to_row_fragment()
                if variant is not None
                else GermlineVariant.blank_row_fragment(
                    total_variant_attrs=GermlineVariant.total_variant_attrs
                )
            )

    @staticmethod
    def blank_row_fragment() -> Iterable[None]:
        if GermlineVariant.total_variant_attrs is None:
            raise ValueError(
                "GermlineVariant.total_variant_attrs is None - should be a non-negative integer"
            )
        yield None
        yield None
        for _ in range(
            MINIMUM_SCNIR_GERMLINE_VARIANTS, MAXIMUM_SCNIR_GERMLINE_VARIANTS + 1
        ):
            yield from GermlineVariant.blank_row_fragment(
                total_variant_attrs=GermlineVariant.total_variant_attrs
            )
