#ifndef CMC_OUTPUT_TRIXI_CMC_VTU_WRITER_HXX
#define CMC_OUTPUT_TRIXI_CMC_VTU_WRITER_HXX

#include "cmc.hxx"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

namespace cmc::output::trixi
{

/* Forward declaration of the parallel vtu writer */
class ParallelUnstructuredGridWriter;

/* Declaration of one data array, carrying a name, the vtk type and the number of components */
struct ArrayDescription
{
    std::string name;
    std::string vtk_type;
    std::int32_t number_of_components;
};

/* A small unstructured grid (.vtu-file) writer collecting the points and cells of the unstructured mesh as well as data variables.
 * It uses the "appended raw" binary encoding and writes them in the layout ParaView expects. */
class UnstructuredGridWriter
{
public:
    UnstructuredGridWriter(std::int64_t numberOfPoints, std::int64_t numberOfCells);

    /* Collects all coodinates x,y,z per point: size = 3 * num_points values */
    template <class T>
    void SetPoints(std::vector<T> pointCoordinates);

    void SetCells(std::vector<std::int64_t> connectivity, std::vector<std::int64_t> offsets,
                  std::vector<std::uint8_t> cellTypes);

    template <class T>
    void AddPointData(std::string name, std::int32_t number_of_components, std::vector<T> values);

    template <class T>
    void AddCellData(std::string name, std::int32_t number_of_components, std::vector<T> values);

    void Write(const std::string& fileName) const;
    
    friend class ParallelUnstructuredGridWriter;
private:
    using ArrayValues = std::variant<std::vector<double>, std::vector<float>, std::vector<std::int64_t>,
                                     std::vector<std::int32_t>, std::vector<std::uint8_t>>;

    /* Struct carrying the description of an array as well as it's values */
    struct DataArray
    {
        ArrayDescription description;
        ArrayValues values;
    };

    const ArrayDescription& GetPointsDescription() const;
    std::vector<ArrayDescription> GetPointDataDescriptions() const;
    std::vector<ArrayDescription> GetCellDataDescriptions() const;
    std::int64_t GetNumberOfPoints() const;
    std::int64_t GetNumberOfCells() const;
    template <class T>
    static DataArray MakeDataArray(std::string name, std::int32_t number_of_components, std::vector<T> values);
    static std::uint64_t GetNumberOfBytes(const DataArray& data_array);
    static std::vector<ArrayDescription> CollectDescriptions(const std::vector<DataArray>& data_arrays);
    static void CheckSize(std::size_t actual_size, std::int64_t expected_size, const std::string& array_name);
    static void WriteArrayHeader(std::ofstream& output, const DataArray& data_array, std::uint64_t& appended_offset);
    static void WriteArrayData(std::ofstream& output, const DataArray& data_array);

    std::int64_t number_of_points_;
    std::int64_t number_of_cells_;
    bool has_points_{false};
    bool has_cells_{false};
    DataArray points_;
    std::vector<DataArray> cell_arrays_;
    std::vector<DataArray> point_data_;
    std::vector<DataArray> cell_data_;
};

inline
UnstructuredGridWriter::UnstructuredGridWriter(std::int64_t numberOfPoints, std::int64_t numberOfCells)
    : number_of_points_(numberOfPoints), number_of_cells_(numberOfCells)
{
    const bool hasNegativeSize = numberOfPoints < 0 || numberOfCells < 0;
    if (hasNegativeSize)
    {
        throw std::invalid_argument("The number of points and cells for the UnstructuredGridWriter cannot be negative");
    }
}

template <class T>
void
UnstructuredGridWriter::SetPoints(std::vector<T> pointCoordinates)
{
    this->CheckSize(pointCoordinates.size(), 3 * this->number_of_points_, "Points");
    this->points_ = this->MakeDataArray("Points", 3, std::move(pointCoordinates));
    this->has_points_ = true;
}

inline void
UnstructuredGridWriter::SetCells(std::vector<std::int64_t> connectivity,
                                 std::vector<std::int64_t> offsets,
                                 std::vector<std::uint8_t> cellTypes)
{
    this->CheckSize(offsets.size(), this->number_of_cells_, "offsets");
    this->CheckSize(cellTypes.size(), this->number_of_cells_, "types");

    const std::int64_t lastOffset = offsets.empty() ? 0 : offsets.back();
    this->CheckSize(connectivity.size(), lastOffset, "connectivity");

    this->cell_arrays_.clear();
    this->cell_arrays_.push_back(this->MakeDataArray("connectivity", 1, std::move(connectivity)));
    this->cell_arrays_.push_back(this->MakeDataArray("offsets", 1, std::move(offsets)));
    this->cell_arrays_.push_back(this->MakeDataArray("types", 1, std::move(cellTypes)));
    this->has_cells_ = true;
}

template <class T>
void
UnstructuredGridWriter::AddPointData(std::string name, std::int32_t number_of_components, std::vector<T> values)
{
    this->CheckSize(values.size(), number_of_components * this->number_of_points_, name);
    this->point_data_.push_back(this->MakeDataArray(std::move(name), number_of_components, std::move(values)));
}

template <class T>
void
UnstructuredGridWriter::AddCellData(std::string name, std::int32_t number_of_components, std::vector<T> values)
{
    this->CheckSize(values.size(), number_of_components * this->number_of_cells_, name);
    this->cell_data_.push_back(this->MakeDataArray(std::move(name), number_of_components, std::move(values)));
}

inline const ArrayDescription&
UnstructuredGridWriter::GetPointsDescription() const
{
    if (not this->has_points_)
    {
        throw std::runtime_error("vtu: points must be set before their description is queried");
    }
    return this->points_.description;
}

inline std::vector<ArrayDescription>
UnstructuredGridWriter::GetPointDataDescriptions() const
{
    return this->CollectDescriptions(this->point_data_);
}

inline std::vector<ArrayDescription>
UnstructuredGridWriter::GetCellDataDescriptions() const
{
    return this->CollectDescriptions(this->cell_data_);
}

inline std::int64_t
UnstructuredGridWriter::GetNumberOfPoints() const
{
    return this->number_of_points_;
}

inline std::int64_t
UnstructuredGridWriter::GetNumberOfCells() const
{
    return this->number_of_cells_;
}

inline void
UnstructuredGridWriter::Write(const std::string& fileName) const
{
    const bool isComplete = this->has_points_ && this->has_cells_;
    if (!isComplete)
    {
        throw std::runtime_error("The UnstructuredGridWriter needs points and cells! Set them first before calling Write!");
    }

    std::ofstream output(fileName, std::ios::binary);
    if (!output)
    {
        throw std::runtime_error("The file " + fileName + " cannot be opened!");
    }

    constexpr bool is_little_endian = (std::endian::native == std::endian::little);
    constexpr std::string_view byte_order = is_little_endian ? "LittleEndian" : "BigEndian";

    /* The arrays are written to <AppendedData> in the same order in which
     * their headers appear in the XML part. */
    std::vector<const DataArray*> write_order;
    std::uint64_t appended_offset = 0;

    /* Write the file header */
    output << "<?xml version=\"1.0\"?>\n"
           << "<VTKFile type=\"UnstructuredGrid\" version=\"2.2\" byte_order=\"" << byte_order
           << "\" header_type=\"UInt64\">\n"
           << "  <UnstructuredGrid>\n"
           << "    <Piece NumberOfPoints=\"" << this->number_of_points_ << "\" NumberOfCells=\""
           << this->number_of_cells_ << "\">\n";

    /* Write the points header */
    output << "      <Points>\n";
    this->WriteArrayHeader(output, this->points_, appended_offset);
    write_order.push_back(&this->points_);
    output << "      </Points>\n";

    /* Write the cells header */
    output << "      <Cells>\n";
    for (const DataArray& cellArray : this->cell_arrays_)
    {
        this->WriteArrayHeader(output, cellArray, appended_offset);
        write_order.push_back(&cellArray);
    }
    output << "      </Cells>\n";

    /* Write the point data header */
    output << "      <PointData>\n";
    // Loop over all point data arrays: declare each array and remember it for the binary part.
    for (const DataArray& point_array : this->point_data_)
    {
        this->WriteArrayHeader(output, point_array, appended_offset);
        write_order.push_back(&point_array);
    }
    output << "      </PointData>\n";

    /* Write the cell data header */
    output << "      <CellData>\n";
    for (const DataArray& cellDataArray : this->cell_data_)
    {
        this->WriteArrayHeader(output, cellDataArray, appended_offset);
        write_order.push_back(&cellDataArray);
    }
    output << "      </CellData>\n";

    output << "    </Piece>\n"
           << "  </UnstructuredGrid>\n"
           << "  <AppendedData encoding=\"raw\">\n"
           << "_";

    /* Write the data from each array in the same order as declared in the hedaer section */
    for (const DataArray* const data_array : write_order)
    {
        this->WriteArrayData(output, *data_array);
    }

    output << "\n  </AppendedData>\n"
           << "</VTKFile>\n";

    if (!output)
    {
        throw std::runtime_error("The UnstructuredGridWriter failed writing to " + fileName);
    }
}

/* Map a data type to the corresponding VTK XML data type name */
template <class T>
constexpr std::string_view GetVtkTypeName()
{
    if constexpr (std::is_same_v<T, double>)
    {
        return "Float64";
    }
    else if constexpr (std::is_same_v<T, float>)
    {
        return "Float32";
    }
    else if constexpr (std::is_same_v<T, std::int64_t>)
    {
        return "Int64";
    }
    else if constexpr (std::is_same_v<T, std::int32_t>)
    {
        return "Int32";
    }
    else if constexpr (std::is_same_v<T, std::uint8_t>)
    {
        return "UInt8";
    }
    else
    {
        static_assert(!std::is_same_v<T, T>, "Unsupported VTK data array type.");
    }
}

template <class T>
UnstructuredGridWriter::DataArray
UnstructuredGridWriter::MakeDataArray(std::string name, std::int32_t number_of_components, std::vector<T> values)
{
    ArrayDescription description{std::move(name), std::string(GetVtkTypeName<T>()), number_of_components};
    return DataArray{std::move(description), ArrayValues(std::move(values))};
}

inline std::uint64_t UnstructuredGridWriter::GetNumberOfBytes(const DataArray& data_array)
{
    return std::visit([](const auto& values)
        {
            using ValueType = typename std::decay_t<decltype(values)>::value_type;
            return static_cast<std::uint64_t>(values.size() * sizeof(ValueType));
        },
        data_array.values);
}

inline std::vector<ArrayDescription>
UnstructuredGridWriter::CollectDescriptions(const std::vector<DataArray>& data_arrays)
{
    std::vector<ArrayDescription> descriptions;
    descriptions.reserve(data_arrays.size());

    for (const DataArray& data_array : data_arrays)
    {
        descriptions.push_back(data_array.description);
    }

    return descriptions;
}

inline void
UnstructuredGridWriter::CheckSize(std::size_t actual_size, std::int64_t expected_size,
                                  const std::string& array_name)
{
    const bool is_size_matching = (static_cast<std::int64_t>(actual_size) == expected_size);
    if (!is_size_matching) [[unlikely]]
    {
        throw std::invalid_argument("The size of the  array '" + array_name + "' is not as expected!");
    }
}

inline void
UnstructuredGridWriter::WriteArrayHeader(std::ofstream& output, const DataArray& data_array,
                                         std::uint64_t& appended_offset)
{
    const ArrayDescription& description = data_array.description;
    output << "        <DataArray type=\"" << description.vtk_type << "\" Name=\"" << description.name
           << "\" NumberOfComponents=\"" << description.number_of_components
           << "\" format=\"appended\" offset=\"" << appended_offset << "\"/>\n";
    appended_offset += sizeof(std::uint64_t) + GetNumberOfBytes(data_array);
}

inline void
UnstructuredGridWriter::WriteArrayData(std::ofstream& output, const DataArray& data_array)
{
    const std::uint64_t num_bytes = GetNumberOfBytes(data_array);
    output.write(reinterpret_cast<const char*>(&num_bytes), sizeof(num_bytes));

    std::visit([&output, num_bytes](const auto& values)
        {
            const bool has_data = num_bytes > 0;
            if (has_data)
            {
                output.write(reinterpret_cast<const char*>(values.data()),
                             static_cast<std::streamsize>(num_bytes));
            }
        },
        data_array.values);
}

} 

#endif /* !CMC_OUTPUT_TRIXI_CMC_VTU_WRITER_HXX */

