// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: MIT
// Copyright (C) 2019 - 2026 by the AxiSEM3D authors
//
// This file is part of the AxiSEM3D library. See the LICENSE file for details.
//
// -----------------------------------------------------------------------------

/*
  This is a tool which is used to generate inparam_defaults.hpp from the yaml
  input files in /examples/template_develop/input/.

  Cmake will compile this tool and run it to produce the inparam_defaults.hpp
  when compiling axisem3d.
*/

#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "InparamYAML.hpp"
#include "bstring.hpp"
#include "mpi.hpp"
#include "yaml/Yaml.hpp"

// InparamYAML::parse calls mpi::bcast; but this tool is only run serially.
// This is a dummy function used for this tool, instead of altering InparamYAML::parse
namespace mpi {
  void
  bcast(std::vector<std::string>&, int) {
  }
} // namespace mpi

namespace {
  // argv[1] is the output path or --verify, so the inputs are argv[2..argc)
  std::vector<std::string>
  collectInputs(int argc, char* argv[]) {
    std::vector<std::string> inputs;
    for (int i = 2; i < argc; i++) {
      inputs.push_back(argv[i]);
    }
    return inputs;
  }

  // derive the C++ namespace from the file name. For example,
  // "inparam.model.yaml" becomes "modelDefault"
  std::string
  makeNamespace(const std::string& path) {

    const std::string::size_type slash = path.find_last_of("/\\");
    std::string base;
    if (slash == std::string::npos){
      base = path;
    } else {
      base = path.substr(slash +1);
    }

    const std::string prefix = "inparam.";
    const std::string suffix = ".yaml";
    bool fileNameAcceptable = true;

    // Check that file name is long enough
    if(base.size() <= prefix.size() + suffix.size()){
      fileNameAcceptable = false;
    }
    // check that file name starts with "inparam"
    if(base.compare(0, prefix.size(), prefix) != 0){
      fileNameAcceptable = false;
    }
    // check that file name ends with "yaml"
    if(base.compare(base.size() - suffix.size(), suffix.size(), suffix) != 0){
      fileNameAcceptable = false;
    }

    if (fileNameAcceptable != true) {
      throw std::runtime_error("axisem3d_yaml_parameters || "
          "input file must be named inparam.<stem>.yaml || " + path);
    }
    const std::string stem =
        base.substr(prefix.size(), base.size() - prefix.size() - suffix.size());
    return stem + "Default";
  }

  // Using a C++ raw literal instead of escaping reserved characters in the yaml
  std::string
  convertToRawLiteral(const std::string& preprocessedText) {
    const std::string closingSequence = ")axisem3d_delim\"";
    // check that the delimiter doesn't already exist in the string
    if (preprocessedText.find(closingSequence) != std::string::npos) {
      throw std::runtime_error("axisem3d_yaml_parameters || "
          "content contains the raw-literal closing sequence || "
          "input cannot include the sequence: \"axisem3d_delim\"");
    }
    return "R\"axisem3d_delim(" + preprocessedText + closingSequence;
  }

  struct DefaultInput {
    std::string path;
    std::string namespaceName;
    std::string literal;
  };

  DefaultInput
  processFile(const std::string& fname) {
    const std::string namespaceName = makeNamespace(fname);

    std::vector<std::string> lines =
        bstring::readLines(fname, "axisem3d_yaml_parameters");
    const std::string& preprocessedText = InparamYAML::preprocess(lines, fname);

    Yaml::Node root;
    try {
      Yaml::Parse(root, preprocessedText);
    } catch (const std::exception& e) {
      throw std::runtime_error("axisem3d_yaml_parameters || "
          "embedded text does not parse || " + fname + " || " + e.what());
    }
    if (root.IsNone()) {
      throw std::runtime_error("axisem3d_yaml_parameters || "
          "parsed root is None || " + fname);
    }

    return DefaultInput{fname, namespaceName, convertToRawLiteral(preprocessedText)};
  }

  // ****** header generation ******

  // Generates the section of the header which contains the namespace declaration
  std::string
  generateNamespaceBlock(const DefaultInput& input) {
    std::ostringstream os;
    os << "namespace " << input.namespaceName << " {\n"
       << "\n"
       << "  //  the parameter tree of the source yaml, re-parsed in memory\n"
       << "  inline Yaml::Node\n"
       << "  build() {\n"
       << "    Yaml::Node root;\n"
       // the std::string wrap selects the string-content overload; a bare
       // const char* would bind to the filename overload instead
       << "    Yaml::Parse(root, std::string(" << input.literal << "));\n"
       << "    return root;\n"
       << "  }\n"
       << "\n"
       << "} // namespace " << input.namespaceName << "\n"
       << "\n";
    return os.str();
  }

  // license header, the source file list, includes
  std::string
  generateHeaderPreamble(const std::vector<DefaultInput>& inputs) {
    std::ostringstream os;
    os << "// -----------------------------------------------------------------------------\n"
       << "//\n"
       << "// SPDX-License-Identifier: MIT\n"
       << "// Copyright (C) 2019 - 2026 by the AxiSEM3D authors\n"
       << "//\n"
       << "// This file is part of the AxiSEM3D library. See the LICENSE file for details.\n"
       << "//\n"
       << "// -----------------------------------------------------------------------------\n"
       << "//\n"
       << "//  auto-generated by axisem3d_yaml_parameters from\n";
    for (const DefaultInput& input : inputs) {
      os << "//  " << input.path << "\n";
    }
    os << "//  do not edit this file by hand; it is regenerated at build time\n"
       << "\n"
       << "#pragma once\n"
       << "\n"
       << "#include \"yaml/Yaml.hpp\"\n"
       << "\n"
       << "namespace inparam {\n"
       << "\n";
    return os.str();
  }

  std::string
  generateHeader(const std::vector<DefaultInput>& inputs) {
    std::ostringstream os;
    os << generateHeaderPreamble(inputs);
    for (const DefaultInput& input : inputs) {
      os << generateNamespaceBlock(input);
    }
    os << "} // namespace inparam\n";
    return os.str();
  }

  // ****** commands ******

  int
  verify(const std::vector<std::string>& inFnames) {
    int rc = 0;
    for (const std::string& fname : inFnames) {
      try {
        processFile(fname);
        std::cout << "axisem3d_yaml_parameters || verify OK || Input yaml file: "
            << fname << std::endl;
      } catch (const std::exception& e) {
        std::cerr << "axisem3d_yaml_parameters || verify FAILED || "
            "Input yaml file: " << fname << " || " << e.what() << std::endl;
        rc = 1;
      }
    }
    return rc;
  }


  void
  generate(const std::string& outFname, const std::vector<std::string>& inFnames) {
    std::vector<DefaultInput> inputs;
    inputs.reserve(inFnames.size());
    // Process all files before writing anything
    for (const std::string& fname : inFnames) {
      inputs.push_back(processFile(fname));
    }

    const std::string header = generateHeader(inputs);

    std::ofstream out(outFname);
    if (!out) {
      throw std::runtime_error("axisem3d_yaml_parameters || "
          "Cannot open output file for writing || " + outFname);
    }
    out << header;
    out.close();
    if (!out) {
      throw std::runtime_error("axisem3d_yaml_parameters || "
          "Error writing output file || " + outFname);
    }

    std::cout << "axisem3d_yaml_parameters || generated " << outFname << std::endl;
  }

} // anonymous namespace

int
main(int argc, char* argv[]) {
  try {
    if (argc < 3) {
      std::cerr << "Usage:\n"
          << "  axisem3d_yaml_parameters <output.hpp> <input.yaml>...\n"
          << "  axisem3d_yaml_parameters --verify <input.yaml>...\n";
      return 1;
    }
    const std::vector<std::string> inputs = collectInputs(argc, argv);
    if (std::string(argv[1]) == "--verify") {
      return verify(inputs);
    }
    const std::string outputFilename = argv[1];
    generate(outputFilename, inputs);
    return 0;
  } catch (const std::exception& e) {
    std::cerr << e.what() << std::endl;
    return 1;
  }
}
