// Read one alignment stream and retain every co-best read ID for each query.
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <tuple>
#include <vector>

#include "../../src/Includes/SamReader.h"
#include "../../src/Includes/BlastReader.h"
#include "../../src/Includes/Minimap2Reader.h"

struct BestHit {
    int length = 0;
    int edits = 0;
    std::set<int> reads;
};

int main(int argc, char** argv) {
    try {
        if (argc != 3)
            throw std::runtime_error("Usage: figure6_best_hits TOOL QUERY_COUNT < alignments");
        const std::string tool = argv[1];
        std::vector<BestHit> best(std::stoul(argv[2]));
        const auto consider = [&](const Alignment& aln) {
            auto& hit = best.at(aln.queryID);
            const int length = aln.partialMatchSize;
            const int edits = aln.editDistance;
            if (10 * edits > length || length < hit.length ||
                (length == hit.length && edits > hit.edits))
                return;
            if (length != hit.length || edits != hit.edits)
                hit = {length, edits, {}};
            hit.reads.insert(aln.readID);
        };

        constexpr auto max_id = std::numeric_limits<uint32_t>::max();
        if (tool == "BLAST")
            BlastReader("/dev/stdin").forEachAlignment(max_id, consider);
        else if (tool == "minimap2")
            Minimap2Reader("/dev/stdin").forEachAlignment(max_id, consider);
        else if (tool == "PARMIK" || tool == "BWA" || tool == "Bowtie")
            SamReader("/dev/stdin").forEachAlignment(max_id, false, tool != "PARMIK", consider);
        else
            throw std::runtime_error("Unknown Figure 6 tool: " + tool);

        for (const auto& hit : best) {
            std::cout << hit.length << '\t' << hit.edits;
            for (const auto read : hit.reads)
                std::cout << '\t' << read;
            std::cout << '\n';
        }
        if (!std::cout) throw std::runtime_error("Could not write best hits");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
