#include <pybind11/pybind11.h>
namespace py = pybind11;

#include <map>

#include <cereal/types/base_class.hpp>

#include <ROL_OptimizationProblem.hpp>
#include <ROL_OptimizationSolver.hpp>
#include <ROL_StatusTest.hpp>
#include <ROL_Stream.hpp>

void init_optimizationsolver(py::module& m) {
  // ROL::OptimizationSolver<double>
  //

  py::class_<ROL::OptimizationSolver<double>,
             std::shared_ptr<ROL::OptimizationSolver<double>>>(
      m, "OptimizationSolver")
      .def(py::init<ROL::OptimizationProblem<double>&, ROL::ParameterList&>())
      .def("solve",
           [](ROL::OptimizationSolver<double>& instance, bool print_output,
              const std::shared_ptr<ROL::StatusTest<double>>& status) {
             ROL::nullstream quiet;
             std::ostream& out = print_output ? std::cout : quiet;
             instance.solve(out, status, true);
           }, py::arg("print_output") = true, py::kw_only(),
           py::arg("status") = nullptr,
           "Solve the problem. The optional status test runs alongside ROL's "
           "standard tests and returns False to stop.")
      .def("getAlgorithmState",
           &ROL::OptimizationSolver<double>::getAlgorithmState);
}
