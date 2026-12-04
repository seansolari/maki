#include "maki/classify/utils.hpp"

void BlockVector::resize(std::size_t size_) {
  B.resize(size_);
  Bp.resize(size_);
}

void BlockVector::update() {
  oneapi::tbb::parallel_invoke(
      [&] { sdsl::util::set_to_value(B, 0); },
      [&] { sdsl::util::init_support(BpRank, &Bp); },
      [&] { sdsl::util::init_support(BpSelect, &Bp); });
}

void setToOne(sdsl::bit_vector &bv, std::size_t begin_, std::size_t end_) {
  while (begin_ < end_) {
    bv[begin_++] = 1;
  }
}
