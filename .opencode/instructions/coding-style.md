# Coding Style Guidelines for This Project

## Design Philosophy
The primary goal of development is to identify and implement isolated abstractions. This approach enables reuse, reduces the overall codebase size, and significantly increases software reliability. These rules must be strictly followed in all generated or suggested code.

## File Naming and Structure
- File extensions: `.cpp` and `.hpp` only.
- Every file must start with a detailed header comment that includes:
  1) File name (duplicated)
  2) Purpose of the file
  3) Brief description
- Auxiliary small classes used only inside one file (e.g., comparators) should be defined in `.cpp` files, not in headers.

## Naming Conventions
- **Classes, structs, enums, functions, types**: `CamelCase` (starting with capital letter)
- **Variables, function parameters, data members**: `snake_case` (lowercase with underscores)
- **No trailing underscore** in any identifier (`x` instead of `x_`)
- **No underscores at all** in variable names if possible (to avoid potential collisions with standard library names)
- When parameter name conflicts with member name → add `_` suffix to parameter only:
```cpp 
void SetValue(int value_) { value = value_; }
```
- Getter functions: no Get prefix
```cpp 
int X() const { return x; }
```
- Setter functions: Set prefix
```cpp 
void SetX(int new_x) { x = new_x; }
```
- Enum values: lowercase snake_case, with min and max markers when appropriate
```cpp 
enum class GeneratorType
{
    min,
    shape = min,
    material,
    velocity,
    max = velocity
};
```
- Names must be carefully considered and must be clear, correct words that accurately reflect the intended meaning (consistent across similar concepts), using appropriate parts of speech, and avoiding unnecessary abbreviations. As a rule, aim for single-word names for types and variables. Single-letter names are acceptable only for loop counters and a few standard abbreviations such as `tmp`, `src`, `buf`, `ptr`.

## Smart Pointers and Ownership
- Never use raw pointers `T*` unless absolutely necessary
- Prefer `std::unique_ptr<T>`` for exclusive ownership
- Use `std::shared_ptr<T>` only when shared ownership is truly required
- Use `std::string_view` instead of `const char*` when the string is guaranteed to outlive the call
- Use `std::string` when ownership is needed

## Class Design Principles
- Mark final classes with `final`
- Minimize public interface — expose only what is necessary
- Keep methods short and focused (avoid long functions)
- Declare all member functions `private` and `const` initially — relax only when required
- Prefer implementation in .hpp for small interface-implementing or helper classes
- Use factory pattern for object creation when appropriate
- Do not use `this->` unless absolutely necessary:
```cpp
void SetValue(int value_) { value = value_; } // preferred
// instead of: this->value = value_;
```
## Formatting and Layout
- Indentation: tabs at the beginning of line, then spaces only
- Braces style: Allman style (opening brace on new line)
- Spaces around operators: `= + - * / == != && || ,`
- Maximum line length: 80–90 characters
- Use symmetric line breaks when exceeding the limit
- Single-line comments should not be separated from the following code by an empty line
- Logical blocks (classes, functions, major sections) separated by:
```cpp
/*****************************************************************************/
```
- Function declarations with no parameters must include `void`:
```cpp
void Update(void);
```
- Function calls with long argument lists: opening paren on new line
```cpp
std::complex<double> eigenvalue = PatternAnalysis
(
    x_port1_r, x_port1_i, nev, freq, epsilonr, tanloss
);
```

## Comments
- All new methods, functions, classes must have Doxygen-style comments
- Overridden methods (override) do not need comments
- Comments must be complete English sentences
- Every meaningful code block should have a short explanatory comment in English

## Includes and Namespaces
- Include order (proximity to implementation):
1) Own header (if any)
2) Project-specific headers
3) External libraries
4) Standard library headers
- Separate semantic groups with empty lines
- Never use `using namespace xxx`; especially in .hpp files
- Use namespace aliases and type aliases to shorten long names:
```cpp
namespace core::mesh::triangular
{

/*****************************************************************************/

using StringsSet = std::unordered_set<std::string_view>;

/*****************************************************************************/

/*! \class GMSH
*   \brief The class performs triangular meshing via invoking the external
*   `gmsh` program.
*/
class GMSH final : public Base<Topology::triangular>
{
   public:

   using Parent = Base;
   using MeshType = core::Type<Mesh<Topology::triangular>>;

   // another code
}
```
- If it is necessary to implement helper functions that are not class members, they should be placed in a dedicated auxiliary header file Auxiliary.hpp.
```cpp
/*! \file Auxiliary.hpp
*   \brief Auxiliary helper functions for working with elements.
*/

#pragma once

#include <string>

namespace model
{

/*****************************************************************************/

/*!
*  \brief Find layouts available in results.
*  \param element some element in Results directory
*  \return layouts available in results
*/
inline std::vector<std::string> FindLayouts(Element& element)
{
   if (auto results = model::Ancestor<Results>(element, false))
   {
      if (!results->Layouts()->Empty())
      {
         return results->Layouts()->Keys();
      }
   }

   return std::vector<std::string>{"void"};
}

/*****************************************************************************/

/*!
*  \brief Calculate view canvas size.
*  \param view view to be used
*  \return canvas size
*/
inline std::array<double, 2> ViewSize(View& view)
{
   if (auto window = view.Window())
   {
      auto size = window->GetActualSize();

      return {(double)size[0], (double)size[1]};
   }

   return {nan, nan};
}

/*****************************************************************************/

} // namespace
``` 

## Variable Declaration
- Prefer auto for variable declarations when type is obvious
- When initializing with a braced list or constructor call, place the explicit type on the right-hand side:
```cpp
auto waveguide_size = std::array<double, 3>{0.02286, 0.01016, 0.04};
auto points = std::vector<Vec3d>{...};
auto x = std::string{};
auto mesh = LoadMesh("file.msh");
// instead of:
std::array<double, 3> waveguide_size = {0.02286, 0.01016, 0.04};
std::vector<Vec3d> points = {...};
```

## Example
```cpp
/*! \file MySolver.hpp
*   \brief Example of simple solver implementation.
*/

#include <memory>

class MySolver final
{
   using FiniteSpacePointer = std::unique_ptr<mfem::FiniteElementSpace>;
   using BilinearFormPointer = std::unique_ptr<mfem::BilinearForm>;

   public:

   explicit MySolver(const mfem::Mesh& mesh, int order);
   
   ~MySolver() = default;

   void AssembleSystem();
   
   void Solve();

   private:
   
   const mfem::Mesh& mesh;
   
   int order;

   FiniteSpacePointer fe_space;
   
   BilinearFormPointer bilinear_form;
};

/*****************************************************************************/

MySolver::MySolver(const mfem::Mesh& mesh_, int order_)
:
mesh(mesh_),
order(order_)
{
}

/*****************************************************************************/

void MySolver::AssembleSystem()
{
    // Create finite element space if not yet initialized
    if (!fe_space)
    {
        fe_space = std::make_unique<mfem::ParFiniteElementSpace>
        (
            &mesh,
            finite_element_collection.get(),
            order,
            mfem::Ordering::byVDIM
        );
    }

    // Create bilinear form if not yet initialized
    if (!bilinear_form)
    {
        bilinear_form = std::make_unique<mfem::BilinearForm>(fe_space.get());

        // Add diffusion term
        bilinear_form->AddDomainIntegrator
        (
            std::make_unique<mfem::DiffusionIntegrator>(one)
        );
    }

    bilinear_form->Assemble();
}
```