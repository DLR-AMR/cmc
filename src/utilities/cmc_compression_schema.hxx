#ifndef CMC_COMPRESSION_SCHEMA_HXX
#define CMC_COMPRESSION_SCHEMA_HXX

namespace cmc
{

enum CompressionSchema
{
    CompressionSchemaUndefined,
    PatchLossyIDWMultiResExtraction,
    PatchLossyRBFMultiResExtraction,
    PatchLossyRBF2DExtMultiResExtraction,
    PatchLosslessMultiResExtraction,
    PatchNearLosslessMultiResExtraction,
    PatchLosslessPCP4MultiResExtraction,
    ParallelNearLosslessFastMultiResExtraction,
    ParallelLosslessMultiResExtraction,
    ParallelLossyRBFMultiResExtraction,
    ParallelLossyIDWMultiResExtraction,
    ParallelLossyIDWMultiDataMultiResExtraction,
    ParallelMultiResExtraction
};

}

#endif /* !CMC_COMPRESSION_SCHEMA_HXX */