#include <thread>
#include <catch2/catch_all.hpp>
#include <hexed/Stopwatch.hpp>

TEST_CASE("Stopwatch") {
  hexed::Stopwatch watch;
  REQUIRE(watch.time() == 0.);
  REQUIRE(!watch.running());
  REQUIRE(watch.cpu_time() == 0.);
  REQUIRE(watch.has_wall_time());
  watch.start();
  REQUIRE_THROWS(watch.start()); // can't start a pausewatch that's already running
  std::this_thread::sleep_for(std::chrono::milliseconds(100));
  REQUIRE(watch.running());
  REQUIRE(watch.time() == Catch::Approx(.1).epsilon(1e-1));
  REQUIRE(watch.cpu_time() > 1.); // who knows what this number should actually be so i think this is the best we can do
  watch.pause();
  REQUIRE(!watch.running());
  REQUIRE_THROWS(watch.pause()); // can only pause a running pausewatch
  REQUIRE(watch.time() == Catch::Approx(.1).epsilon(1e-1));
  REQUIRE(watch.cpu_time() > 1.); // who knows what this number should actually be so i think this is the best we can do
  watch.start();
  std::this_thread::sleep_for(std::chrono::milliseconds(200));
  watch.pause();
  REQUIRE(watch.time() == Catch::Approx(.3).epsilon(1e-1));
  watch.reset();
  REQUIRE(watch.time() == 0.);
  hexed::Stopwatch watch1;
  watch1.start();
  watch.start();
  std::this_thread::sleep_for(std::chrono::milliseconds(200));
  REQUIRE_THROWS(watch + watch1);
  watch1.pause();
  watch.pause();
  hexed::Stopwatch sum = watch + watch1;
  REQUIRE(sum.time() == Catch::Approx(.4).epsilon(.1));
  REQUIRE(sum.cpu_time() == Catch::Approx(watch.cpu_time() + watch1.cpu_time()));
  double watch_time = watch.cpu_time();
  watch += sum;
  REQUIRE(watch.time() == Catch::Approx(.6).epsilon(.1));
  REQUIRE(watch.cpu_time() == Catch::Approx(watch_time + sum.cpu_time()));
  hexed::Stopwatch no_wall(false);
  no_wall.start();
  std::this_thread::sleep_for(std::chrono::milliseconds(100));
  no_wall.pause();
  REQUIRE(no_wall.time() == 0.);
  REQUIRE(no_wall.cpu_time() > 1.);
  REQUIRE(!no_wall.has_wall_time());
}
