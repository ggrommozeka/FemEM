# Coding Style Guidelines

## Design Philosophy

The primary goal of development is to identify and implement isolated abstractions. This approach enables reuse, reduces the overall codebase size, and significantly increases software reliability. These rules must be strictly followed in all generated or suggested code.

Applications built on top of a library must keep the presentation layer thin: model data, business logic and state live in the library, the application only displays and edits them. New functionality must be implemented in the library first and only exposed to the application through its public interface.

## Scope and Standards

This document is self-contained. It describes coding rules, architectural patterns and best practices that can be applied to any C++23 project without prior knowledge of a particular codebase. All examples are generic.

Fixed standards used by the rules below:

- Language standard: **C++23** (`CMAKE_CXX_STANDARD 23`)
- Logging: **spdlog** with `std::format`-style format strings
- Testing: **GoogleTest**
- Build system: **CMake**

GUI applications built on wxWidgets must additionally follow the framework-specific rules in `coding-style-gui.md` (events, widgets, ownership, i18n, build).

## File Naming and Structure

- File extensions: `.cpp` and `.hpp` only.
- Every file must start with a detailed header comment that includes:
  1) File name (duplicated)
  2) Purpose of the file
  3) Brief description
- Use `#pragma once` in every header instead of include guards.
- Module layout pattern: public interface at the module root, implementations in an `impl/` subdirectory, concrete `final` classes in the same `impl/`:
```
src/model/geometry/Geometry.hpp             // interface
src/model/geometry/impl/StandardGeometry.hpp // default implementation
src/model/geometry/impl/shape/Box.hpp         // concrete final class
```
- Tests live in a `test/` subdirectory of the corresponding module: `src/model/geometry/test/GeometryTest.cpp`.
- Header-only helper files with free functions are named `Auxiliary.hpp` (one per module: `src/model/base/Auxiliary.hpp`, `src/core/mesh/Auxiliary.hpp`). They contain `inline` functions and internal invariant checks.
- Central helper headers at the project root:
  - `Constants.hpp` — project-wide `static constexpr` constants;
  - `Commands.hpp` — application-wide command ID enums (see "Enums");
  - `Events.hpp` / `Events.cpp` — custom application events (see "Event-driven communication").
- One class per file. Exception: tiny header-only helper classes, which live directly in `.hpp` with inline bodies (`tree/node/impl/*.hpp`, `utils/CircularBuffer.hpp`).
- Auxiliary small classes used only inside one file (e.g., comparators, translation-unit-local implementation helpers) must be defined in `.cpp` files (in an anonymous namespace), not in headers.
- File names of central type headers use initial capitals: `Types.hpp`, `Constants.hpp`, `Auxiliary.hpp`, `Logger.hpp`, `Commands.hpp`, `Events.hpp`.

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
- Enum values: lowercase snake_case, with min and max markers when appropriate (see "Enums").
- Names must be carefully considered and must be clear, correct words that accurately reflect the intended meaning (consistent across similar concepts), using appropriate parts of speech, and avoiding unnecessary abbreviations. As a rule, aim for single-word names for types and variables. Single-letter names are acceptable only for loop counters and a few standard abbreviations such as `tmp`, `src`, `buf`, `ptr`.
- Pointer type aliases use suffixes `Pointer` / `ConstPointer` / `WeakPointer`:
```cpp
using ObjectPointer = std::shared_ptr<Object>;
using ConstObjectPointer = std::shared_ptr<const Object>;
using WeakObjectPointer = std::weak_ptr<Object>;
using WeakConstObjectPointer = std::weak_ptr<const Object>;
```
- Every derived class declares `using Parent = <base class>;` and uses it for constructors and base class calls:
```cpp
class MainWindow : public Window
{
	public:
	using Parent = Window;
	MainWindow(const Font& font);
```
- Booleans describing state read naturally: `is_alive`, `has_children`, `need_fit_view`, `faces_enabled`.

## Namespaces

- **Namespace structure mirrors the directory structure 1:1**, one namespace per directory level:
```cpp
namespace company::product::core::mesh::triangular
namespace company::product::model
namespace company::product::ui::window
namespace company::product::ui::content::properties::property::boolean
```
- Open the namespace on a single line; close it with `} // namespace` (optionally with the full name in long files).
- `using namespace xxx;` is **forbidden in headers**. In `.cpp` files it is allowed at the top, right after the includes, to shorten qualified names:
```cpp
// ui/src/window/MainWindow.cpp
using namespace company::product::ui;
using namespace company::product::model;
```
- Use **anonymous namespaces** in `.cpp` files for translation-unit-local implementation helpers and classes:
```cpp
// ui/src/tree/Node.cpp
namespace
{
	struct Context { ... };
	struct NodeBuilder final : model::RecursiveVisitor { ... };
}
```
- Use namespace-scope free functions (not class statics) for utilities: `company::product::utils::*`, `company::product::ToString`.
- A namespace may be closed and reopened to place `std` specializations in between:
```cpp
namespace company::product { ... } // Type<T> definition

namespace std
{
	template<typename T> struct hash<company::product::Type<T>> { ... };
}

namespace company::product { ... } // more code
```
- Type aliases shortening long third-party names live inside namespaces:
```cpp
using Path = std::filesystem::path;
using Shape = company::product::model::Shape;
using Status = product::Status;
```

## Smart Pointers and Ownership

- Never use raw pointers `T*` unless absolutely necessary.
- **Ownership rule: factories return `shared_ptr`, containers hold `shared_ptr`, parents hold `weak_ptr`:**
```cpp
using ObjectPointer = std::shared_ptr<Object>;
using WeakObjectPointer = std::weak_ptr<Object>; // parent/upward references
```
- Prefer `std::unique_ptr<T>` for exclusive ownership (operations, commands, menus, tooltips).
- Use `std::shared_ptr<T>` only when shared ownership is truly required.
- Object hierarchies that need to re-acquire ownership derive from `std::enable_shared_from_this<T>`:
```cpp
class Node : public std::enable_shared_from_this<Node> { ... };
// re-acquire: auto node = added_node->shared_from_this();
```
- Use `std::string_view` instead of `const char*` when the string is guaranteed to outlive the call; use `std::string` when ownership is needed.
- **Framework-owned hierarchies** (widget trees, UI object graphs): raw pointers are acceptable only for parent/child relations where the framework owns the children. Document such members explicitly:
```cpp
Grid* grid; //!< property grid
// Destroyed by framework:
```
- Third-party libraries provide their own smart-pointer types (e.g. `Handle(...)`, `vtkSmartPointer`); use them as-is, do not wrap them in project types.
- When a framework copies objects by pointer (e.g. event cloning), the `new` expression is allowed; ownership belongs to the framework.

## Class Design Principles

- Mark leaf (concrete) classes with `final`. Intermediate abstract classes are not final.
- Minimize public interface — expose only what is necessary.
- Keep methods short and focused (avoid long functions).
- Declare all member functions `private` and `const` initially — relax only when required.
- Prefer implementation in .hpp for small interface-implementing or helper classes.
- Use factory pattern for object creation when appropriate (see "Typed factory (Type<T> / Fab<T>)").
- Do not use `this->` unless absolutely necessary:
```cpp
void SetValue(int value_) { value = value_; } // preferred
// instead of: this->value = value_;
```
- Method layout inside a class body: `public:` first, then `private:`; access specifier on its own line; member functions before data members.
- Tiny value/result structs with `operator==` defaulted:
```cpp
struct ObjectInfo
{
	bool operator==(const ObjectInfo&) const = default;

	std::string path; //!< local path to object
	std::shared_ptr<Object> pointer; //!< shared pointer to object
};
```
- **No Pimpl idiom**: members are direct values or pointers; the framework handles its own implementation details.
- The interface is the contract: document virtual methods thoroughly, including what exceptions they may throw (see "Comments").

## Architectural Patterns

Each pattern is described as: purpose, when to apply, structure, example.

### Interface / Standard* / concrete class layering

**Purpose.** Separate the contract from the implementation and allow several concrete kinds of one interface.

**When to apply.** An abstraction has one dominant default implementation plus several concrete specializations.

**Structure.** Three layers:
1. Abstract interface at the module root (pure virtual methods, no data members).
2. `Standard*` class in `impl/` — the default implementation covering the common behavior.
3. Concrete `final` classes in `impl/` — specializations combining the interface and the standard implementation (multiple inheritance is allowed when it composes orthogonal behaviors).

```cpp
// model/geometry/Geometry.hpp
class Geometry
{
	public:
	static constexpr std::string_view interface_string = __("Geometry");
	virtual Type<Geometry> Type(void) const = 0;
	virtual bool IsValid(void) const = 0;
	virtual double Volume(void) const = 0;
};

// model/geometry/impl/StandardGeometry.hpp
class StandardGeometry { /* common implementation */ };

// model/geometry/impl/shape/Box.hpp
class Box : public Shape, public StandardGeometry { ... };

// model/geometry/impl/export/BRepGeometry.hpp
class BRepGeometry final : public Geometry, public StandardGeometry { ... };
```

### Typed factory (Type<T> / Fab<T>)

**Purpose.** Replace hand-written `switch`/`if-else` dispatch when creating objects of an interface whose concrete kinds are defined by one or more enumerations.

**When to apply.** An interface has many concrete kinds described by a product of enumerations (e.g. mesh topology × mesh generator). The factory must:
- list all available types (`Types()`),
- create instances by type (`Create(type, args...)`),
- reject invalid type combinations at compile/link time,
- produce `std::shared_ptr<T>`.

**Structure.**
- Enumerations use the `min`/`max` sentinel convention (see "Enums").
- `Type<T>` is a typed wrapper around the enumeration members. It can be constructed via `Type<T>::Create<Enum...>()`, converted to `int` (unique index within the product), converted to `std::string_view` (readable type name), and compared for equality.
- Helper bases `TypeImpl1<E>`, `TypeImpl2<E1, E2>`, `TypeImpl3<E1, E2, E3>` provide the machinery for interfaces defined by one, two or three enumerations: they store the values, validate the range against `min`/`max`, and provide `Rank()`, `Size()`, `Min()`, `Max()` plus conversions to `int` (row-major index over the product) and `std::string_view` (member names concatenated with spaces).
- `Fab<T>` provides `Types()` (all registered types) and `Create(type, args...)` (indexes into a static generator array; `CODE_ASSERT`s that the index is valid and that the created instance's type matches the requested one).
- `Create<Enums...>()` is declared in the primary template but defined only by explicit specialization macros: any unregistered combination fails at **link time**.

```cpp
// utility/common/Type.hpp
template<typename T> class Type
{
	template<typename... Enums> static Type<T> Create(void);
	static constexpr int Rank(void);
	static constexpr int Size(void);
	constexpr operator int() const;
	constexpr operator std::string_view() const;
	constexpr bool operator==(const Type<T>& rhs) const;
};

// helper base for interfaces defined by a single enumeration
template<typename E> class TypeImpl1
{
	public:
	using Enum = E;

	TypeImpl1(E type, const char* const* names)
	:
	type(type),
	names(names)
	{
		CODE_ASSERT
		(
			(int)type >= (int)E::min && (int)type <= (int)E::max &&
			"type is outside the range of allowed values"
		);
	}

	static constexpr int Rank(void) { return 1; }
	static constexpr int Min(void) { return (int)E::min; }
	static constexpr int Max(void) { return (int)E::max; }
	static constexpr int Size(void) { return (int)E::max - (int)E::min + 1; }

	constexpr operator E() const { return type; }
	constexpr operator int() const { return static_cast<int>(type); }
	constexpr operator std::string_view() const { return names[static_cast<int>(type)]; }

	constexpr bool operator==(const TypeImpl1& rhs) const { return type == rhs; }

	private:

	E type;

	const char* const* names;
};

// macro generating the explicit specialization of Create for one enumeration
#define SPECIALIZE_TYPE_CREATE_FUNC_1(Interface, Enum) \
template<> Type<Interface> Type<Interface>::Create<Enum>(void) \
{ \
	return {Enum}; \
}
```

**Per-interface specialization.** Each interface declares its `Type<T>` specialization in its public header:

```cpp
// model/material/Material.hpp
enum class MaterialType
{
	min,
	metal = min,
	plastic,
	rubber,
	max = rubber
};

template<> class Type<model::Material> : public TypeImpl1<model::MaterialType>
{
	public:
	using Self = Type<model::Material>;
	template<typename Enum> static Self Create(void);
	private:
	Type(Enum type) : TypeImpl1(type, names) {}
	static constexpr const char* names[] = { "metal", "plastic", "rubber" };
};
```

**Registration.** One `*Fab.cpp` per interface, placed next to the concrete classes in `impl/`:

```cpp
// model/material/impl/MaterialFab.cpp
namespace company::product
{
template<> SPECIALIZE_TYPE_CREATE_FUNC_1(model::Material, model::MaterialType::metal);
template<> SPECIALIZE_TYPE_CREATE_FUNC_1(model::Material, model::MaterialType::plastic);
template<> SPECIALIZE_TYPE_CREATE_FUNC_1(model::Material, model::MaterialType::rubber);
}

// Specialize and instantiate Fab<Material>::Types() and Fab<Material>::Create(...):
template<> const std::vector<Type<Material>>& Fab<Material>::Types(void)
{
	static const std::vector<Type<Material>> types =
	{
		Type<Material>::Create<MaterialType::metal>(),
		Type<Material>::Create<MaterialType::plastic>(),
		Type<Material>::Create<MaterialType::rubber>()
	};
	return types;
}

template<> template<typename... Args> std::shared_ptr<Material> Fab<Material>::Create
(
	Type<Material> type, Args&&... args
)
{
	// Elements in the generator array MUST match those in the types array.
	DECLARE_GENERATOR(Material);

	static const Generator generators[] =
	{
		DEFINE_GENERATOR(model::material::Metal),
		DEFINE_GENERATOR(model::material::Plastic),
		DEFINE_GENERATOR(model::material::Rubber)
	};

	int index = Indices().at(type);

	CODE_ASSERT(index >= 0 && index < Size(generators) && "cannot create instance of type unknown to Fab");

	auto instance = generators[index](std::forward<Args>(args)...);

	CODE_ASSERT(instance->Type() == type && "actual type does not match the requested one");

	return instance;
}
```

Generator macros (`utility/common/Fab.hpp`):

```cpp
#define DECLARE_GENERATOR(Interface) \
using Generator = std::function<std::shared_ptr<Interface>(Args&&...)>;

#define DEFINE_GENERATOR(Class) \
[](Args&&... args) \
{ \
	return std::make_shared<Class>(std::forward<Args>(args)...); \
}
```

**Usage.** `Type<T>` and `Fab<T>` are used by all layers, including the UI:

```cpp
auto material = Fab<Material>::Create(Type<Material>::Create<MaterialType::metal>(), ...);
auto name = std::string(Type<Material>::Create<MaterialType::plastic>()); // "plastic"
```

**Adding a new concrete type (step by step):**
1. Add the value to the enumeration inside `min`/`max`.
2. Add the corresponding name to the `names` array in the `Type<T>` specialization.
3. Add a `SPECIALIZE_TYPE_CREATE_FUNC_1` (or `_2`/`_3`) line in the `*Fab.cpp`.
4. Add the concrete `final` class in `impl/` and a `DEFINE_GENERATOR(Class)` entry — position in the generator array must match the position in the `Types()` array.

### Command pattern

**Purpose.** Represent a change to a data structure as an object, decoupling the computation of the change (builder) from its application, and enabling deferred or batched execution.

**When to apply.** UI operations that must modify a model tree in a batch, undoable actions, or operations computed asynchronously and applied later.

**Structure.**
- A small abstract interface with a single virtual action method (e.g. `Apply()`).
- Concrete command structs holding the captured state needed to perform the action.
- A builder that computes a list of commands from two snapshots.
- Commands are kept in a `std::list<std::unique_ptr<Command>>` (or similar) and applied in FIFO order.

```cpp
// tree/Command.hpp
struct Command
{
	virtual ~Command() = default;
	/*! \brief Apply the command to the original data structure. */
	virtual void Apply() = 0;
};

// tree/command/Add.hpp
struct Add final : Command
{
	Add(NodePointer root, NodePointer node, size_t position);
	void Apply() override;
	private:
	NodePointer root; //!< the existing root node
	NodePointer node; //!< the node to be added
	size_t position; //!< node position among its siblings
};
```

```cpp
// tree/command/Builder.cpp
void Builder::Apply()
{
	while (!commands.empty())
	{
		commands.front()->Apply();
		commands.pop_front();
	}
}
```

### Strategy / Decorator

**Purpose.** Define a family of interchangeable algorithms behind one interface and compose them at runtime.

**When to apply.** A component with several interchangeable implementations (storage backends, exporters, validators) where combinations are needed (e.g. caching + fallback).

**Structure.** A pure interface; concrete strategies; decorators wrapping another strategy of the same interface and adding behavior (caching, fallback, logging).

```cpp
// preferences/Storage.hpp
class Storage
{
	public:
	virtual ~Storage() = default;
	virtual std::optional<Config> Load() = 0;
	virtual bool Store(const Config& config) = 0;
};

// runtime composition
auto storage = std::make_shared<CachedStorage>
(
	std::make_shared<StorageWithFallback>
	(
		std::make_shared<JsonStorage>(distribution_config),
		std::make_shared<DefaultStorage>()
	)
);
```

### Fluent builder with &&-qualified methods

**Purpose.** Build a complex immutable value step by step with a readable chain, while preventing misuse.

**When to apply.** A struct with many optional fields (visual options, export settings) that should be built in one expression.

**Structure.**
- The builder owns a copy of the value being built.
- Every setter mutates the copy and returns `std::move(*this)`.
- Setters are `&&`-ref-qualified: they can only be called on temporaries, forcing the `Builder(...).Set(...).Set(...).Done()` chain and forbidding retention of a half-built builder.
- `Done()` returns the resulting value.

```cpp
// visualization/Options.hpp
struct OptionsBuilder
{
	OptionsBuilder(const Options& options_): options{options_} {}

	OptionsBuilder Highlight(bool value) &&
	{
		options.highlight = value;
		return std::move(*this);
	}

	OptionsBuilder FacesEnabled(bool value) &&
	{
		options.faces_enabled = value;
		return std::move(*this);
	}

	/*! \brief Construct the resulting options. */
	const Options& Done() &&
	{
		return options;
	}

	private:
	Options options; //!< current options
};

// usage (chaining on a temporary is enforced by &&):
const auto& result = OptionsBuilder(defaults).Highlight(true).FacesEnabled(false).Done();
```

### Visitor pattern

**Purpose.** Perform operations over a heterogeneous set of element types without adding virtual methods to the elements (open/closed principle).

**When to apply.** The set of element types is stable but the set of operations grows (tree building, property panel generation, serialization).

**Structure.**
- A `Visitor` interface declares an overloaded `Visit(ConcreteType&, void* context)` for every element type.
- Elements expose `Apply(Visitor&, void* context)` (or an `Accept` counterpart); each concrete element overrides it to call `visitor.Visit(*this, context)`.
- The compiler statically selects the right overload inside the element's override, producing double dispatch.
- Implementations that only need a subset of types define the remaining overloads as empty stubs in the `.cpp` file.

```cpp
// model/Visitor.hpp
class Visitor
{
	public:
	virtual ~Visitor() = default;
	virtual void Visit(Shape& object, void* context) = 0;
	virtual void Visit(Component& object, void* context) = 0;
	virtual void Visit(Mesh& object, void* context) = 0;
};

// model/Shape.hpp (interface)
class Shape
{
	public:
	virtual void Apply(Visitor& visitor, void* context) = 0;
};

// model/impl/Box.hpp (concrete)
void Box::Apply(Visitor& visitor, void* context)
{
	visitor.Visit(*this, context); // statically calls Visit(Box&, ...)
}
```

### Event-driven communication

**Purpose.** Decouple components: a sender broadcasts an event; any number of listeners react without knowing each other.

**When to apply.** Application-level notifications (configuration changed, model changed, selection changed) that affect many panels, and UI refresh loops.

**Structure and rules.**

1. **Event classes** derive from the framework event base, store the payload as a member, expose typed accessors, and implement `Clone()` by re-invoking the constructor:
```cpp
// Events.hpp
class ConfigChangedEvent : public EventBase
{
	public:
	ConfigChangedEvent(EventType event_type, int source_id, ConfigPointer previous);
	Event* Clone() const override;
	const Config& Previous() const;
	private:
	ConfigPointer previous; //!< previous configuration
};
```
2. **Declaration/definition split**: declare the event type in the header, define it once in the `.cpp` (framework-specific macros, e.g. `wxDECLARE_EVENT`/`wxDEFINE_EVENT` in wxWidgets — see `coding-style-gui.md`).
3. **Event bus**: broadcast via a central object (application singleton). **Every subscription in a constructor must be mirrored by unsubscription in the destructor:**
```cpp
auto& app = GetApp();
app.Subscribe(APP_CONFIG_CHANGED, &Panel::OnConfigChanged, this);
app.Subscribe(MODEL_CHANGED, &Panel::OnModelChanged, this);

Panel::~Panel()
{
	auto& app = GetApp();
	app.Unsubscribe(APP_CONFIG_CHANGED, &Panel::OnConfigChanged, this);
	app.Unsubscribe(MODEL_CHANGED, &Panel::OnModelChanged, this);
}
```
4. **Propagation**: handlers that want the event to continue to other handlers explicitly propagate it (wxWidgets: `event.Skip()`).
5. **Emission**: create the event, queue it, process synchronously, then log the execution time (wxWidgets: `AddPendingEvent` + `ProcessPendingEvents`):
```cpp
UpdateModelEvent event(MODEL_CHANGED, reasons, enable_selection, sender_id);
QueueEvent(event);
ProcessEvents();
LOG_DEBUG("Model update event has been emitted ({:.0f} ms)", elapsed.count());
```
6. **Timer-based polling instead of threads**: asynchronous operations are polled with a timer callback (status bar, animation bar, long-running operations). The UI stays single-threaded; the logger is the only cross-thread point.
7. **Platform differences are isolated with preprocessor macros:**
```cpp
#if defined(_WIN32)
#define TAB_CONTAINER TabsWidget
#else
#define TAB_CONTAINER ListWidget
#endif
```

### Macros for repetitive glue

**Purpose.** Hide repetitive boilerplate (registration lines, dispatch stubs) behind self-descriptive local macros.

**When to apply.** The same multi-line pattern repeats for every concrete class in a family (registration, serialization, double dispatch).

**Rules.**
- Macro names are `UPPER_SNAKE_CASE` and describe what they generate.
- Macros are defined in the nearest header that uses them and `#undef`'d (or kept local to an `impl/` directory) to avoid leaking.
- A macro must not hide control flow in a surprising way; prefer wrapping the whole statement with braces.

```cpp
// impl/macros/Serialization.hpp
#define REGISTER_SERIALIZER(Interface, TypeMap)              \
template<> void Serializer<Interface>::Write(TypeMap& map,   \
                                             const Interface& object) \
{                                                            \
	map.set_name(ToString(Interface::Type()));               \
}
```

## Error Handling

- **`CODE_ASSERT` / `USER_ASSERT`** are the dominant error idiom. `CODE_ASSERT` checks internal invariants (programmer errors); `USER_ASSERT` validates user input and object state. Both take a condition and a `std::format`-style message; on failure they throw an exception carrying the source location:
```cpp
// utility/common/Exception.hpp
#define CODE_ASSERT(condition, ...) if (!(condition)) \
{ \
	throw CodeException \
	( \
		std::format("assert failed (" #condition ")" __VA_OPT__(,) __VA_ARGS__), \
		__LINE__, __FUNCTION__, __FILE__ \
	); \
}

#define USER_ASSERT(condition, ...) if (!(condition)) \
{ \
	throw UserException \
	( \
		std::format("check failed (" #condition ")" __VA_OPT__(,) __VA_ARGS__), \
		__LINE__, __FUNCTION__, __FILE__ \
	); \
}
```
Usage:
```cpp
CODE_ASSERT(shared.lock() && "cannot lock weak pointer");
CODE_ASSERT(arguments.size() == 2 && "The problem does not match the parameters");
USER_ASSERT(capacity && "Capacity must be positive.");
```
- **Exception hierarchy**: `Exception` (base: `what()`, optional `traces()`) → `SuperException` (adds symbolized backtraces) → `CodeException` / `UserException`. **Always distinguish user-caused errors from code errors — this classification drives application behavior.**
- Use `static_assert` for compile-time invariants.
- For non-throwing paths across library boundaries use a `Status` result type (success flag + message), possibly with an adapter from platform error codes: `operator Status() const { return Status(!ec, ec.message()); }`.
- **Application-level exception policy**:
  - `UserException` → log and continue (user error, never crash);
  - `CodeException` → report via an internal-error dialog offering Save-and-Exit / Save-and-Continue / Send-Bugreport;
  - foreign exceptions (`std::exception`, third-party failures) → treat as code errors.
- A re-entrancy counter guards against an exception raised inside the exception handler (fatal → terminate the program).
- Guard all non-main-thread calls with a main-thread assertion macro:
```cpp
#define ENSURE_MAIN_THREAD() GetApp().EnsureMainThread(__FILE__, __LINE__)
```
- Defensive fallback in constructors instead of throwing: collect error strings, log a critical message and set a default state.

## Logging

- spdlog with **`std::format`-style format strings** (`{}` placeholders), never `<<` streaming.
- One macro set per domain, prefixed by the domain name (library-wide set, per-subsystem sets like meshing, solver, UI):
```cpp
// utility/common/Logger.hpp
#define LOG_TRACE(format, ...) if (auto _l = spdlog::get("Project")) { _l->trace(format __VA_OPT__(,) __VA_ARGS__); }
#define LOG_DEBUG(format, ...) if (auto _l = spdlog::get("Project")) { _l->debug(format __VA_OPT__(,) __VA_ARGS__); }
#define LOG_INFO(format, ...)  if (auto _l = spdlog::get("Project")) { _l->info(format __VA_OPT__(,) __VA_ARGS__); }
#define LOG_WARNING(format, ...) if (auto _l = spdlog::get("Project")) { _l->warn(format __VA_OPT__(,) __VA_ARGS__); }
#define LOG_ERROR(format, ...) if (auto _l = spdlog::get("Project")) { _l->error(format __VA_OPT__(,) __VA_ARGS__); }
#define LOG_CRITICAL(format, ...) if (auto _l = spdlog::get("Project")) { _l->critical(format __VA_OPT__(,) __VA_ARGS__); }
```
- Usage example: `LOG_ERROR("Element '{}' is not valid: '{}'.", path, reason);`
- Libraries must not create loggers; the application registers the logger with sinks (`spdlog::register_logger`).
- Log levels: `trace`/`debug` for development, `info` for normal flow, `warning` for recoverable anomalies, `error`/`critical` for failures.

## Enums

- **Scoped `enum class` everywhere**; no unscoped enums, no `typedef`.
- **`min`/`max` sentinel pattern** for iterable enums: the first meaningful value is aliased as `min`, the last as `max`. This enables iteration, array sizing and generic conversion:
```cpp
enum class MaterialType
{
	min,
	metal = min,
	plastic,
	rubber,
	max = rubber
};
```
- Generic enum → strings conversion iterates the sentinels:
```cpp
// utility/string/EnumToStrings.hpp
template<typename T> std::vector<std::string> EnumToStrings(void)
{
	auto result = std::vector<std::string>{};
	for (auto type = (int)T::min; type <= (int)T::max; ++type)
	{
		result.push_back(CamelCase(ToString(static_cast<T>(type))));
	}
	return result;
}
```
- Bit-flag enums with explicit powers of two:
```cpp
enum class Reason
{
	time_changed      = 1 << 0,
	property_changed  = 1 << 1,
	tree_changed      = 1 << 2,
	name_changed      = 1 << 3,
	camera_changed    = 1 << 4,
	operation_updated = 1 << 5,
	model_reload      = 1 << 6,
};
```
- **Command-ID enums** (application commands routed through the framework event system): sequential ranges chained from a base value (e.g. the framework's highest reserved ID), each range with explicit `Min`/`Max` markers, plus a reserved dynamic range for runtime-created IDs:
```cpp
enum WindowCommands
{
	ID_Window_Min = BASE_ID + 1,
	ID_Main_Window = ID_Window_Min,
	ID_Log_Window,
	ID_Properties_Window,
	ID_Window_Max = ID_Properties_Window
};
enum ToolbarCommands
{
	ID_Run = ID_Window_Max + 1,
	ID_Stop,
	ID_Reset,
	ID_Toolbar_Highest = ID_Reset
};
enum DynamicCommands
{
	ID_Dynamic_Start,
	ID_Dynamic_End = ID_Dynamic_Start + 1024, // reserved for dynamically created menus
	ID_Dynamic_Highest = ID_Dynamic_End
};
```
The wxWidgets variant (ranges chained from `wxID_HIGHEST`) is described in `coding-style-gui.md`.
- Enum ↔ string via a central `ToString<T>` / `ToValue<T>` / `ToValueSafe<T>` template API (with explicit specializations), not hand-written `switch` in each caller.
- Static lookup maps for enum → display data (icon, label, color):
```cpp
static std::unordered_map<State, StateInfo> states_info =
{
	{State::succeeded, {"succeeded", "icons/state/success.png", Color::green}},
	{State::executing, {"executing", "icons/state/stop.png",    Color::blue}},
	{State::failed,    {"failed",    "icons/state/fail.png",    Color::red}}
};
```

## Modern C++ and Templates

- Language standard: **C++23**.
- Prefer `auto` for variable declarations when type is obvious; when initializing with a braced list or constructor call, place the explicit type on the right-hand side (see "Variable Declaration").
- `std::format` / `std::vformat` are used pervasively for strings, paths, titles, messages.
- Custom `std::formatter` specializations enable `std::format` for user types:
```cpp
template<> struct std::formatter<Vector3> { ... };
```
- Concepts from `<concepts>` plus custom ones:
```cpp
template<typename T> concept integral = std::is_integral_v<T>;
template<typename T> concept floating = std::is_floating_point_v<T>;
template<typename T> concept arithmetic = integral<T> || floating<T>;
```
- `if constexpr` for compile-time dispatch. A `static_assert(0, "...")` in the final `else` branch is an intentional idiom: the branch is discarded before instantiation for every valid case, so the assert only fires if a new value is added without a branch:
```cpp
template<Topology T> constexpr int Size(void)
{
	if constexpr (T == Topology::linear) { return 2; }
	else if constexpr (T == Topology::triangular) { return 3; }
	else if constexpr (T == Topology::quadrilateral) { return 4; }
	else { static_assert(0, "unknown type"); }
}
```
- `std::span` for read-only buffer parameters; `std::variant` for closed type lists.
- Prefer type aliases over inheritance when a new meaning is needed; use a distinct `struct`/`class` wrapper when stronger typing is required (e.g. `struct Markup : std::string` prevents passing a raw string where markup is expected).
- Templates may open/close namespaces to place `std::` specializations in between (see "Namespaces").

## Strings, Conversion and Localization

- Central conversion API: `ToString<T>`, `ToValue<T>`, `ToValueSafe<T>` (with fallback), plus string helpers `Head`, `Tail`, `ClearString`, `LeftTrimString`, `RightTrimString`, `BeginUpperCase`, `BeginLowerCase`, `LowerCase`, `CamelCase`.
- Non-throwing parse helpers return `std::optional`: `std::optional<double> StringToDouble(const std::string& string);`.
- i18n: a translation macro (e.g. `_("...")` or `__("...")`) wraps every user-visible string, including enum names and interface display names. The localization function is injectable at runtime.
- Format strings and messages are `std::format`-style; never concatenate strings with `+` or `std::stringstream` where `std::format` fits.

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
std::complex<double> eigenvalue = ComputeEigenvalue
(
	x_real, x_imag, count, frequency, epsilon, loss
);
```
- Constructor initializer lists: each member on its own line with `:` on a new line:
```cpp
Solver::Solver(const Mesh& mesh_, int order_)
:
mesh(mesh_),
order(order_)
{
}
```

## Comments

- All new methods, functions, classes must have Doxygen-style comments with `/*! ... */`.
- **Every public member is documented**, even trivial destructors, with `\brief`, `\param`, `\return`; `\exception` for throwing interface methods:
```cpp
/*!
*  \brief Get shared pointer to sub-object available at given path.
*  \param relative_path path to sub-object relative to this object
*  \exception throws exception if path is not valid or object is not in proper state
*  \return non-empty shared pointer
*/
virtual ObjectPointer SubObject(const std::string& relative_path) = 0;
```
- `/*! \class Name ... \brief ... */` for classes, `/*! \struct Name ... */` for structs, `/*! \enum Name ... */` for enums, `/*! \file Name.hpp \brief ... */` for files.
- Data members use trailing `//!<` comments:
```cpp
std::string path; //!< local path to object
ConfigPointer previous; //!< previous configuration
```
- Overridden methods (override) do not need comments.
- Comments must be complete English sentences.
- Every meaningful code block should have a short explanatory comment in English.
- Inline rationale comments explain *why*, not *what*:
```cpp
// Bottom-up collapse nodes (required for win32 tree implementation).
```

## Includes Order

- Include order (proximity to implementation):
1) Own header (if any)
2) Project-specific headers
3) External libraries
4) Standard library headers
- Separate semantic groups with empty lines.
- Never use `using namespace xxx` in `.hpp` files (allowed at top of `.cpp`, see "Namespaces").
- Use namespace aliases and type aliases to shorten long names (see "Namespaces").
- Helper functions that are not class members go into a dedicated auxiliary header `Auxiliary.hpp` of the module (see "File Naming and Structure").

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

## Build System

- CMake, `project(... VERSION ...)`, C++23: `set(CMAKE_CXX_STANDARD 23)` with `CMAKE_CXX_EXTENSIONS OFF`.
- **Explicit source lists, no `file(GLOB ...)`** for production sources (GLOB is allowed only for generated schemas and tool sources). Group source lists by directory with comments.
- Headers are installed with modern `FILE_SET`:
```cmake
target_sources(project-lib PUBLIC FILE_SET project_headers TYPE HEADERS BASE_DIRS src)
```
- Shared library exports symbols via an explicit API macro (`PROJECT_API`) with `visibility hidden`.
- In-tree install prefix: `set(CMAKE_INSTALL_PREFIX ${PROJECT_SOURCE_DIR}/install)`; runtime RPATH `$ORIGIN/../lib`; post-install scripts adjust RPATH.
- Build info (version, git hash, build date) is generated by a custom CMake target (`build_info.cpp`).
- Warning flags: GCC/Clang `-Wall -Wextra -Wpedantic -Werror=return-type`; MSVC `/bigobj /fp:precise /Zc:preprocessor`.
- ccache is auto-detected; CI runs sanitizer builds (ASan).

## Testing

- GoogleTest; one test file per module under a `test/` subdirectory: `src/model/geometry/test/GeometryTest.cpp`.
- Tests use public factory APIs (`Fab<Mesh>::Create`), not internals.
- Tests that generate data use local temporary directories (`TemporaryDir()`).
- Asynchronous operations are polled in tests with a wait helper:
```cpp
static void wait(OperationPointer& operation, const Clock::time_point& end_time)
{
	while (operation->State() == Operation::State::executing && Clock::now() < end_time)
	{
		operation->Poll();
	}
}
```

## Third-Party Numerical Libraries (MFEM)

Numerical cores may be built on top of a third-party FEM library such as **MFEM**. MFEM is a separate dependency: it is compiled independently and its internal conventions are not subject to these rules. This section defines the rules for the **boundary** between the project and MFEM, and lists the MFEM practices worth adopting.

### Boundary rules

- **Use MFEM types as-is.** Do not rename, wrap in proxy classes, or translate MFEM types, methods or files into project naming conventions. MFEM uses `Get`-prefixed getters (`GetDimension`, `GetNE`, `GetVertices`), `camelCase` methods and members, lowercase file names, and the single `mfem` namespace. The naming rules above apply to project-authored code; code that talks to MFEM calls its API verbatim.
- **Ownership at the boundary follows the library.** MFEM stores raw owning pointers as members and documents ownership with flags (e.g. `Mesh* mesh` plus `own_data`). Either wrap MFEM-owning objects with `std::unique_ptr` (with an appropriate deleter) or honor the library's ownership flags; do not force `shared_ptr`-for-everything inside MFEM-visible code. Document who deletes what (see "Comments").
- **Precision is centralized in `real_t`.** Define a project-level `real_t` alias (default `double`) and align it with the MFEM build (`MFEM_USE_SINGLE` / `MFEM_USE_DOUBLE`). Numeric data passed into MFEM (`mfem::Vector`, `GridFunction`, coefficients) must use the matching precision to avoid silent conversions.

### Error handling

- **Build MFEM with exceptions enabled** (`MFEM_USE_EXCEPTIONS=YES`). By default MFEM terminates the process on errors (`MFEM_ABORT`, `MFEM_VERIFY`), which would violate the "never crash on user errors" policy. With exceptions on, MFEM throws `mfem::ErrorException`; classify it in the rethrow-inspecting helper like any third-party failure:
```cpp
catch (const mfem::ErrorException& ex) { return {ex.what(), "", false}; } // treat as code error
```
- Pre-validate user input at the boundary with the project's `USER_ASSERT` so invalid parameters never reach MFEM's fatal paths.
- MFEM's `MFEM_ASSERT` (debug-only) vs `MFEM_VERIFY` (always-on) distinction is a good model: decide explicitly whether the project's `CODE_ASSERT` stays active in release builds or is stripped like `MFEM_ASSERT`.
- MFEM messages are printf-style and are forwarded verbatim; they do not follow the project's `std::format`-only logging rule.

### Logging and output

- Redirect MFEM diagnostics into the application logger at startup (`SetOutStream`/`SetErrorStream` or equivalent) so MFEM output goes to the same sinks as the rest of the application.
- Do not reformat MFEM messages with `std::format`; the `std::format`-only rule applies to project-authored strings.

### Build system

- MFEM is found via CMake and linked as a target:
```cmake
find_package(MFEM REQUIRED)
target_link_libraries(simulator-lib PRIVATE mfem)
```
- Fix the MFEM options consistently with the project configuration: `MFEM_USE_EXCEPTIONS=YES`, `MFEM_USE_SINGLE`/`MFEM_USE_DOUBLE` matching `real_t`, and pass through `MFEM_USE_MPI` / `MFEM_USE_CUDA` / `MFEM_USE_OPENMP` from the top-level configuration.
- Enable MFEM's test suite via `MFEM_ENABLE_TESTING` (CTest); do not re-implement it in GoogleTest.

### Practices adopted from MFEM

- **Document ownership and lifetime** for every pointer parameter and return value: state whether ownership is transferred or lent, and let owning members document who deletes them. This is a requirement in MFEM's contributing guidelines and is adopted for the project's own API.
- **Central `real_t`** for all numeric core types (see "Boundary rules").
- **Pinned formatter for style enforcement** (MFEM enforces style mechanically with Artistic Style via `make style`): the project pins one formatting configuration so style is checked by a tool, not by review.
- **Always-on vs debug-only assertions** — separate invariant checks from input validation explicitly (see "Error handling").
- **Numerical validation against reference results** — correctness tests for solver/FEM code are checked against analytic solutions and MFEM reference examples, not only against internal expectations.

## Example

A complete header/implementation pair demonstrating the rules above.

```cpp
/*! \file Solver.hpp
*   \brief Example of solver interface and its implementation.
*/

#pragma once

#include "utility/common/Exception.hpp"
#include "utility/common/Logger.hpp"

#include <memory>
#include <string>
#include <vector>

namespace company::product::solver
{

/*****************************************************************************/

/*! \enum SolverType
*   \brief Supported types of solvers.
*/
enum class SolverType
{
	min,
	direct = min,
	iterative,
	max = iterative
};

/*****************************************************************************/

class Solver;

/*****************************************************************************/

using SolverPointer = std::unique_ptr<Solver>;

/*****************************************************************************/

/*! \class Solver
*   \brief Solves linear systems.
*/
class Solver
{
	public:

	/*!
	*  \brief Class destructor.
	*  \param none
	*  \return none
	*/
	virtual ~Solver() = default;

	/*!
	*  \brief Get type of solver.
	*  \param none
	*  \return type of solver
	*/
	virtual SolverType Type(void) const = 0;

	/*!
	*  \brief Solve the system.
	*  \param right_hand right-hand side vector
	*  \exception throws exception if the matrix is singular
	*  \return solution vector
	*/
	virtual std::vector<double> Solve(const std::vector<double>& right_hand) = 0;
};

/*****************************************************************************/

/*! \class DirectSolver
*   \brief Direct solver implementation.
*/
class DirectSolver final : public Solver
{
	public:

	using Parent = Solver;

	/*!
	*  \brief Class constructor.
	*  \param name name of the solver
	*/
	explicit DirectSolver(std::string name_): name{std::move(name_)} {}

	SolverType Type(void) const override
	{
		return SolverType::direct;
	}

	std::vector<double> Solve(const std::vector<double>& right_hand) override
	{
		CODE_ASSERT(!right_hand.empty() && "Empty right-hand side vector.");

		LOG_INFO("Solving with '{}' solver ({} unknowns).", name, right_hand.size());

		auto solution = right_hand;

		// Placeholder: normalize the vector
		for (auto& value : solution)
		{
			value /= 2.0;
		}

		return solution;
	}

	private:

	std::string name; //!< name of the solver
};

/*****************************************************************************/

/*! \brief Create a solver of the given type.
*   \param type type of the solver
*   \return pointer to the created solver
*/
inline SolverPointer CreateSolver(SolverType type)
{
	switch (type)
	{
	case SolverType::direct:
		return std::make_unique<DirectSolver>("direct");
	case SolverType::iterative:
		// Placeholder: same implementation until an iterative solver is added
		return std::make_unique<DirectSolver>("iterative");
	}

	CODE_ASSERT(false && "Unknown solver type.");
}

/*****************************************************************************/

} // namespace
```

```cpp
/*! \file Solver.cpp
*   \brief Implementation of solver functions.
*/

#include "solver/Solver.hpp"

#include <string>
#include <vector>

using namespace company::product::solver;

/*****************************************************************************/

/*! \brief Print the solution vector.
*   \param solution solution vector to print
*   \return none
*/
void PrintSolution(const std::vector<double>& solution)
{
	LOG_DEBUG("Solution size: {}.", solution.size());
}
```