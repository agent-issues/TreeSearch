#include "ts_neighbours.h"
#include "ts_hsj.h"
#include "ts_sankoff.h"

namespace ts {

std::unique_ptr<NeighbourScorer> make_neighbour_scorer(const DataSet& ds) {
  if (ds.scoring_mode == ScoringMode::HSJ) {
    std::vector<HsjTerm> terms;
    for (const HierarchyBlock& block : ds.hierarchy_blocks) {
      terms.emplace_back(block, ds.hsj_alpha, ds.tip_labels, ds.n_orig_chars,
                         ds.inapp_state, ds.token_states);
    }
    return std::unique_ptr<NeighbourScorer>(
        new TermNeighbours<HsjTerm>(ds.n_tips, std::move(terms)));
  }
  if (ds.scoring_mode == ScoringMode::XFORM) {
    const SankoffData data = sankoff_data(ds);
    std::vector<SankoffTerm> terms;
    for (int i = 0; i < data.n_chars; ++i) terms.emplace_back(data, i);
    return std::unique_ptr<NeighbourScorer>(
        new TermNeighbours<SankoffTerm>(ds.n_tips, std::move(terms)));
  }
  return nullptr;
}

} // namespace ts
