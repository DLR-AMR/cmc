#ifndef CMC_OUTPUT_TRIXI_PVTU_WRITER_HXX
#define CMC_OUTPUT_TRIXI_PVTU_WRITER_HXX

#include "cmc.hxx"
#include "utilities/cmc_log_functions.hxx"
#include "output/trixi/cmc_vtu_writer.hxx"

#include <bit>
#include <cstdint>
#include <fstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace cmc::output::trixi
{

/* A writer for the .pvtu file linking the .vtu files from all ranks. 
 * A .pvtu file contains no data. It only declares the arrays that every piece
 * provides and lists the piece files (.vtu) (one for each MPI rank).
 * It is assumed, that the piece sources are given relative to the directory of the .pvtu file.
 * Moreover, all pieces must declare the same arrays (name, type, number of components)
 * in the same order. Empty pieces are valid, if they still declare all arrays in the same order.
 */
class ParallelUnstructuredGridWriter
{
public:
    ParallelUnstructuredGridWriter(ArrayDescription points_description,
                                   std::vector<ArrayDescription> point_data_descriptions,
                                   std::vector<ArrayDescription> cell_data_descriptions,
                                   std::vector<std::string> piece_sources);

    ParallelUnstructuredGridWriter(const UnstructuredGridWriter& piece,
                                   std::vector<std::string> piece_sources);

    void Write(const std::string& file_name) const;

private:
    const std::vector<std::string>& GetPieceSources() const;
    static void WriteArrayDeclaration(std::ofstream& output, const ArrayDescription& description, bool has_name);
    
    ArrayDescription points_description_;
    std::vector<ArrayDescription> point_data_descriptions_;
    std::vector<ArrayDescription> cell_data_descriptions_;
    std::vector<std::string> piece_sources_;
};

inline
ParallelUnstructuredGridWriter::ParallelUnstructuredGridWriter(
    ArrayDescription points_description, std::vector<ArrayDescription> point_data_descriptions,
    std::vector<ArrayDescription> cell_data_descriptions, std::vector<std::string> piece_sources)
    : points_description_(std::move(points_description)),
      point_data_descriptions_(std::move(point_data_descriptions)),
      cell_data_descriptions_(std::move(cell_data_descriptions)),
      piece_sources_(std::move(piece_sources))
{
    if (this->piece_sources_.empty())
    {
        cmc_err_msg("At least a single piece is required to construct a pvtu writer!");
    }
}

inline
ParallelUnstructuredGridWriter::ParallelUnstructuredGridWriter(const UnstructuredGridWriter& piece,
                                                               std::vector<std::string> piece_sources)
    : ParallelUnstructuredGridWriter(piece.GetPointsDescription(), piece.GetPointDataDescriptions(),
                                     piece.GetCellDataDescriptions(), std::move(piece_sources))
{}

inline const
std::vector<std::string>& ParallelUnstructuredGridWriter::GetPieceSources() const
{
    return this->piece_sources_;
}

inline void
ParallelUnstructuredGridWriter::Write(const std::string& file_name) const
{
    std::ofstream output(file_name);
    if (!output)
    {
        cmc_err_msg("The output file ", file_name, " cannot be opened!");
    }

    constexpr bool is_little_endian = std::endian::native == std::endian::little;
    constexpr std::string_view byte_order = is_little_endian ? "LittleEndian" : "BigEndian";

    /* We are utilizing version 2.2 for the pieces using the VTK 9 Lagrange point ordering */
    output << "<?xml version=\"1.0\"?>\n"
           << "<VTKFile type=\"PUnstructuredGrid\" version=\"2.2\" byte_order=\"" << byte_order
           << "\" header_type=\"UInt64\">\n"
           << "  <PUnstructuredGrid GhostLevel=\"0\">\n";

    output << "    <PPoints>\n";
    this->WriteArrayDeclaration(output, this->points_description_, false);
    output << "    </PPoints>\n";

    output << "    <PPointData>\n";
    /* Loop over all point data arrays and declare each of them */
    for (const ArrayDescription& description : this->point_data_descriptions_)
    {
        this->WriteArrayDeclaration(output, description, true);
    }
    output << "    </PPointData>\n";

    output << "    <PCellData>\n";
    /* Loop over all cell data arrays and declare each of them */
    for (const ArrayDescription& description : this->cell_data_descriptions_)
    {
        this->WriteArrayDeclaration(output, description, true);
    }
    output << "    </PCellData>\n";

    /* Loop over all pieces (one per MPI rank) and list their files */
    for (const std::string& pieceSource : this->piece_sources_)
    {
        output << "    <Piece Source=\"" << pieceSource << "\"/>\n";
    }

    output << "  </PUnstructuredGrid>\n"
           << "</VTKFile>\n";

    if (!output)
    {
        cmc_err_msg("Writing of the parallel unstructured writer to ", file_name, " did not succeed!");
    }
}

inline void
ParallelUnstructuredGridWriter::WriteArrayDeclaration(std::ofstream& output,
                                                      const ArrayDescription& description, bool has_name)
{
    output << "      <PDataArray type=\"" << description.vtk_type << "\"";
    if (has_name)
    {
        output << " Name=\"" << description.name << "\"";
    }
    output << " NumberOfComponents=\"" << description.number_of_components << "\"/>\n";
}

} 

#endif /* !CMC_OUTPUT_TRIXI_PVTU_WRITER_HXX */
