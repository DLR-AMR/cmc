#ifndef CMC_AMR_LOSSY_PAR_MULTI_RES_EXTRACTION_UTIL_HXX
#define CMC_AMR_LOSSY_PAR_MULTI_RES_EXTRACTION_UTIL_HXX

#include "utilities/cmc_bits.hxx"
#include "utilities/cmc_bits_vector.hxx"
#include "utilities/cmc_huffman_coder.hxx"
#include "utilities/cmc_bits_stream_decoder.hxx"
#include "mpi/cmc_mpi.hxx"
#include "utilities/cmc_error_domain.hxx"
#include "t8code/cmc_t8_mesh.hxx"
#include "amr/cmc_amr_compression_utils.hxx"

#include <array>
#include <limits>
#include <execution>
#include <cfloat>
#include <string>

namespace cmc::par::lossy::multi_res
{

inline constexpr bool kEnforceStrictErrorBoundChecking = true;
inline constexpr int32_t kMaxPresentElementLevelUnknown = -1;

template<int32_t DIM>
concept Dimension = (DIM >= 1 && DIM <= 4);

/* Set the number of adjacent data points that will be coarsened given a certain dimensionality */
template<int32_t DIM>
constexpr int kPackSize;
template<>
constexpr int kPackSize<1> = 2;
template<>
constexpr int kPackSize<2> = 4;
template<>
constexpr int kPackSize<3> = 8;
template<>
constexpr int kPackSize<4> = 16;

using VarInfoType = uint32_t;
using SizeType = uint64_t;
constexpr SizeType kNumCharsVariableName = 256;
inline const MPI_Datatype MPI_SIZE_TYPE = MPI_UINT64_T;

constexpr int kMaxPossibleInitialRefinementLevel = 64;

constexpr int kRootRank = 0;
constexpr int kTagMeshEncoding = 1000;

/** Entropy Symbol Definitions **/
using SymbolType = uint16_t;

constexpr inline SymbolType kPredictionWithinBound = 0;

constexpr inline int kResidualMaxDeviationFactor = 255;
static_assert(kResidualMaxDeviationFactor % 2 != 0 && kResidualMaxDeviationFactor > 0 && kResidualMaxDeviationFactor < std::numeric_limits<SymbolType>::max() - 2);

constexpr inline int kEntropySymbolBinSignSwitch = (kResidualMaxDeviationFactor - 1) / 2;

constexpr inline SymbolType kFlagUnpredictable = kResidualMaxDeviationFactor;

constexpr inline SymbolType kProcessEndSymbol = kResidualMaxDeviationFactor + 1;

inline SymbolType
CreateEntropySymbolFromQuantizationBin(const SymbolType bin, const bool is_prediction_greater)
{
    cmc_assert(bin > static_cast<SymbolType>(0) && bin <= static_cast<SymbolType>(kEntropySymbolBinSignSwitch));
    return (is_prediction_greater ? kEntropySymbolBinSignSwitch + bin : bin);
}

inline std::pair<bool, int>
GetQuantizationBinFromEntropySymbol(const SymbolType symbol)
{
    cmc_assert(symbol != kProcessEndSymbol && symbol != kFlagUnpredictable);
    const bool is_prediction_greater = (symbol > kEntropySymbolBinSignSwitch);
    const int bin = (is_prediction_greater ? symbol - kEntropySymbolBinSignSwitch : symbol);
    return std::make_pair(is_prediction_greater, bin);
}

template<ArithmeticType T>
constexpr inline int
MapEntropySymbolToArrayIndex(const SymbolType entropy_symbol)
{
    return static_cast<int>(entropy_symbol);
}

template<ArithmeticType T>
constexpr inline SymbolType
MapArrayIndexToEntropySymbol(int array_idx)
{
    return static_cast<SymbolType>(array_idx);
}

constexpr inline int
GetNumEntropySymbols()
{
    return kResidualMaxDeviationFactor + 2;
}

constexpr inline void
AddProcessEndSymbol(std::array<uint64_t, GetNumEntropySymbols()>& entropy_symbols_frequency, const uint64_t num_local_proc_end_symbols)
{
    /* We store the process-end-symbol in the last array entry */
    entropy_symbols_frequency[GetNumEntropySymbols() - 1] = num_local_proc_end_symbols;
}
/** END OF Entropy Symbol Definitions **/


template<ArithmeticType T, int32_t DIM>
requires Dimension<DIM>
struct ElemEncodingData
{
    std::array<SymbolType, kNumMaxChildrenElements<DIM>> quantization_bins{};
    std::array<T, kNumMaxChildrenElements<DIM>> unpredictable_values{};
    uint32_t num_elements;
};

template<ArithmeticType T>
inline T
GetAbsResidual(const T& value1, const T& value2)
{
    if constexpr (std::is_signed_v<T>)
    {
        return std::fabs(value2 - value1);
    } else
    {
        return (value1 > value2 ? value1 - value2 : value2 - value1);
    }
}

template <ArithmeticType T>
inline void
WriteDataToVTK(t8_forest_t mesh, const std::vector<T>& data, const std::string variable_name, const std::string file_prefix)
{
    cmc_assert(data.size() >= static_cast<size_t>(t8_forest_get_local_num_leaf_elements(mesh)));
    std::vector<double> double_data;
    double_data.reserve(data.size());

    for (int idx{0}; idx < t8_forest_get_local_num_leaf_elements(mesh); ++idx)
    {
        double_data.push_back(static_cast<double>(data[idx]));
    }

    constexpr int kCMCT8BufferSize{1024};
    t8_vtk_data_field_t vtk_data[1];
    snprintf (vtk_data[0].description, kCMCT8BufferSize, "%s", variable_name.c_str());
    vtk_data[0].type = T8_VTK_SCALAR;
    vtk_data[0].data = double_data.data();

    t8_forest_write_vtk_ext (mesh, file_prefix.c_str(), 1, 1, 1, 1, 0, 0, 0, 1, vtk_data);
}

template<ArithmeticType T>
inline T
DeQuantizePrediction(const T prediction, const SymbolType entropy_symbol, const float permitted_abs_error)
{
    cmc_assert(entropy_symbol != cmc::par::lossy::multi_res::kFlagUnpredictable);

    /* Get the quantization bin */
    const auto [was_prediction_greater, quant_bin] = GetQuantizationBinFromEntropySymbol(entropy_symbol);

    const T shift_factor = static_cast<T>((was_prediction_greater ? -2 : +2) * quant_bin);

    return std::fma(shift_factor, permitted_abs_error, prediction);
}

template<ArithmeticType T>
inline std::pair<T, SymbolType>
ProcessPrediction(const T prediction, const T init_value, const float permitted_abs_error)
{
    /* Compute the abslute residual */
    const T residual = GetAbsResidual<T>(prediction, init_value);

    /* Determine whether the prediction is in line with the permitted error */
    if (residual <= permitted_abs_error) [[unlikely]]
    {
        /* Return the prediction with lies within the error-bound */
        return std::make_pair(prediction, kPredictionWithinBound);
    } else if (residual <= kResidualMaxDeviationFactor * permitted_abs_error) [[likely]]
    {
        /* If the residual is within the permitted error interval such that the error can be met by quantization */
        const SymbolType bin = static_cast<SymbolType>(std::floor(residual / (2.0 * permitted_abs_error) + 0.5));

        /* Check in which direction the quantization goes */
        const bool is_prediction_greater = (prediction >= init_value);

        /* Create the entropy symbol from the information above */
        const SymbolType entropy_symbol = CreateEntropySymbolFromQuantizationBin(bin, is_prediction_greater); 

        /* De-Quantize the value */
        const T decompressed_value = DeQuantizePrediction<T>(prediction, entropy_symbol, permitted_abs_error);

        if constexpr (kEnforceStrictErrorBoundChecking)
        {
            /* Check if the decompressed value violates the error bound, if so we flag it as un-predictable */
            if (not IsWithinErrorBound<T>(decompressed_value, init_value, permitted_abs_error)) [[unlikely]]
            {
                /* We flag the value as unpredictable if the decompression violates it */
                return std::make_pair(init_value, kFlagUnpredictable);
            }
        }

        /* Return the de-quantized value */
        return std::make_pair(decompressed_value, entropy_symbol);
    } else
    {
        /* We flag the value as unpredictable */
        return std::make_pair(init_value, kFlagUnpredictable);
    }
}

}

#endif /* !CMC_AMR_LOSSY_PAR_MULTI_RES_EXTRACTION_UTIL_HXX */
