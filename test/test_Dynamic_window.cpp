#include <catch2/catch_all.hpp>
#include <hexed/Dynamic_window.hpp>

TEST_CASE("Dynamic_window") {
  if (hexed::world_size() >= 2) {
    #if HEXED_USE_MPI
    if (hexed::world_rank() == 0) {
      hexed::Dynamic_window dyn_win(sizeof(int), 10, 2);
      auto segment0 = dyn_win.alloc_segment();
      hexed::Mpi_ptr addr = segment0.mpi_address();
      MPI_Send(&addr, 1, MPI_AINT, 1, hexed::tag::null, MPI_COMM_WORLD);
      MPI_Win_fence(0, hexed::Mpi::dynamic_window());
      MPI_Win_fence(0, hexed::Mpi::dynamic_window());
      int i;
      std::memcpy(&i, segment0.data(), sizeof(int));
      REQUIRE(i == 42);
      auto segment1 = std::make_unique<hexed::Dynamic_window::Segment>(dyn_win);
      auto segment2 = dyn_win.alloc_segment();
      REQUIRE(segment2.data() == segment0.data() + 2*sizeof(int));
      auto segment3 = std::make_unique<hexed::Dynamic_window::Segment>(dyn_win);
      auto segment4 = dyn_win.alloc_segment();
      auto segment5 = std::make_unique<hexed::Dynamic_window::Segment>(dyn_win);
      segment1.reset();
      segment3.reset();
      segment5.reset();
      auto segment6 = dyn_win.alloc_segment();
      auto segment7 = dyn_win.alloc_segment();
      auto segment8 = dyn_win.alloc_segment();
      REQUIRE(segment6.data() == segment0.data() + 1*sizeof(int));
      REQUIRE(segment8.data() == segment0.data() + 5*sizeof(int));
      std::vector<std::unique_ptr<hexed::Dynamic_window::Segment>> segments;
      for (int j = 0; j < 30; ++j) {
        segments.push_back(std::make_unique<hexed::Dynamic_window::Segment>(dyn_win));
      }
      std::memcpy(segments.back()->data(), &i, sizeof(int)); // make sure this doesn't segfault
      segments[0].reset();
      segments[18].reset();
      REQUIRE(dyn_win.n_gaps() == 2);
      REQUIRE(dyn_win.capacity() == 70*sizeof(int));
      segments[0] = std::make_unique<hexed::Dynamic_window::Segment>(dyn_win);
      REQUIRE(segments[0]->data() == segment0.data() + 6*sizeof(int));
      for (int j = 20; j < 30; ++j) segments[j].reset();
      REQUIRE(dyn_win.n_gaps() == 1);
      REQUIRE(dyn_win.capacity() == 30*sizeof(int));
      for (int j = 20; j < 30; ++j) segments[j] = std::make_unique<hexed::Dynamic_window::Segment>(dyn_win);
      std::memcpy(segments.back()->data(), &i, sizeof(int)); // make sure this doesn't segfault
    } else if (hexed::world_rank() == 1) {
      hexed::Mpi_ptr ptr;
      MPI_Recv(&ptr, 1, MPI_AINT, 0, hexed::tag::null, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
      MPI_Win_fence(0, hexed::Mpi::dynamic_window());
      int i = 42;
      MPI_Put(&i, sizeof(int), MPI_BYTE, 0, ptr, sizeof(int), MPI_BYTE, hexed::Mpi::dynamic_window());
      MPI_Win_fence(0, hexed::Mpi::dynamic_window());
    } else {
      MPI_Win_fence(0, hexed::Mpi::dynamic_window());
      MPI_Win_fence(0, hexed::Mpi::dynamic_window());
    }
    #endif
  }
}
