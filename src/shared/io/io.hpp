// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: MIT
// Copyright (C) 2019 - 2026 by the AxiSEM3D authors
//
// This file is part of the AxiSEM3D library. See the LICENSE file for details.
//
// -----------------------------------------------------------------------------

//  IO interfaces

#ifndef io_hpp
#define io_hpp

#include <fstream>
#include <memory>

namespace io {
  //////////////////// input/output dirs ////////////////////
  extern std::string gInputDirectory;
  extern std::string gOutputDirectory;
  extern bool gUseDefaultParameters;

  // check dir existence
  bool
  dirExists(const std::string& path);

  // mkdir
  void
  mkdir(const std::string& path);

  // parse arguments
  void
  parseIOArguments(int argc, char* argv[]);

  // verify input/output dirs under executable dir
  void
  verifyDirectories(std::string& warning);

  // pop input dir before filename
  std::string
  popInputDir(const std::string& fname);

  //////////////////// source code dir ////////////////////
  const std::string gProjectDirectory = AXISEM3D_PROJ_DIR;

  //////////////////// runtime verbose ////////////////////
  // verbose levels
  enum class VerboseLevel { None, Essential, Detailed };

  // verbose control
  extern VerboseLevel gVerbose;
  extern bool gVerboseWarnings;

  // setup verbose
  void
  setupVerbose();

  // welcome message
  std::string
  welcome();

  // verbose
  std::string
  verbose();

  //////////////////// cout on root ////////////////////
  // this allows root-only printing with
  // io::cout << "something" << io::endl;
  struct mpi_root_cout {
    // constructor
    mpi_root_cout();

    // mimic cout
    template <typename Type>
    const mpi_root_cout&
    operator<<(const Type& val) const {
      if (mMyWorldRank == mCoutWorldRank) {
        (*mCoutStream) << val;
        mCoutStream->flush();
      }
      return *this;
    }

    // change cout rank
    void
    setMyWorldRank(int rank) {
      if (mMyWorldRank < 0) {
        mMyWorldRank = rank;
      } else {
        throw std::runtime_error("mpi_root_cout::setMyWorldRank || "
                                 "World rank can be set only once.");
      }
    }

    // change cout rank
    void
    setCoutWorldRank(int rank) {
      mCoutWorldRank = rank;
    }

    private:
    // my world rank
    int mMyWorldRank = -1;

    // world rank for cout
    int mCoutWorldRank = 0;

    public:
    // avoid using std::cout in .hpp
    std::ostream* mCoutStream = nullptr;
    std::unique_ptr<std::ofstream> mFileStream = nullptr;
  };

  extern mpi_root_cout cout;
  const std::string endl = "\n";
} // namespace io

#endif /* io_hpp */
