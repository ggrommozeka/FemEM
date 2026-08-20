# GUI and wxWidgets Coding Guidelines

## Scope

This document complements `coding-style.md` and applies to GUI applications built on **wxWidgets 3.3**. All rules from the main document apply unchanged; this file adds the framework-specific conventions.

The GUI application is a thin presentation layer over the core library: model data, business logic and state live in the library, the GUI only displays and edits them through its public interface.

## Framework Basics

- Widget hierarchy: `wxApp` → `wxFrame` / `wxDialog` / `wxPanel` / `wxControl` / `wxPopupWindow`. Custom components subclass the appropriate base (`wxPanel` for panels, `wxDialog` for dialogs, `wxControl` for custom controls).
- **Layout with sizers**, built imperatively in constructors: `wxBoxSizer`, `wxGridSizer`, `wxScrolledWindow`. Always finish with `SetSizerAndFit(sizer)`:
```cpp
auto panel = new wxPanel(this);
auto sizer = new wxBoxSizer(wxVERTICAL);
sizer->Add(toolbar, 1, wxEXPAND);
sizer->Add(view, 100, wxEXPAND);
sizer->Add(status, 1, wxEXPAND);
panel->SetSizerAndFit(sizer);
```
- **Docking via AUI**: custom `wxAuiManager` subclass; pane layout descriptors (position, orientation, order) provided by a dedicated layout factory; the layout is loaded after the main window is shown.
- **Data lists via `wxDataViewCtrl`** with a `wxDataViewModel` (or `wxDataViewIndexListModel`) subclass. Attachment protocol:
```cpp
model = new VisualModel();
view->AppendIconTextColumn("", 0, wxDATAVIEW_CELL_EDITABLE);
view->AssociateModel(model);
model->DecRef();
```
- **Property editing via `wxPropertyGrid`**: customize behavior by overriding `ValueToString`, `StringToValue`, `OnSetValue`, `Reset`, `DoGetEditorClass` in property classes.
- **Custom-painted controls** override `OnPaint` and draw with `wxPaintDC`. Shared visual styles come from a central `Drawings.hpp` header (see "Central Headers"):
```cpp
void Bar::OnPaint(wxPaintEvent&)
{
	wxPaintDC dc(this);
	DrawBarBorder(dc);
	dc.SetPen(PALLETTES[color].pen);
	dc.SetBrush(PALLETTES[color].brush);
	dc.DrawRoundedRectangle(rect.x, rect.y, fillness, rect.height, rounded_radius);
}
```
- **UI refresh via `wxTimer` + `OnTimer` handlers** (status bar, animation bar, logger panel, scene FPS), never with threads. The GUI stays single-threaded; the logger is the only cross-thread point.
- **Platform differences are isolated with preprocessor macros** based on wx build defines:
```cpp
#if defined(__WXMSW__)
#define GRANUM_TAB_CONTAINER wxNotebook
#define GRANUM_TAB_STYLE     wxNB_TOP
#else
#define GRANUM_TAB_CONTAINER wxListbook
#endif
```
Also `__WXGTK20__` for GTK-specific event bindings.
- wxString/encoding: use `wxString::FromUTF8(...)` when converting from `std::string`/UTF-8, and `utf8_string()` when converting back.

## VTK and wxWidgets Integration

### Event-loop ownership

- **wxWidgets owns the event loop and the GUI thread; VTK is a passive rendering engine.** All input and rendering coordination happens inside wx event handlers; VTK never runs its own loop.
- **Never instantiate platform interactors** (`vtkXRenderWindowInteractor`, `vtkWin32RenderWindowInteractor`, ...). Subclass `vtkRenderWindowInteractor` directly and adapt it to the wx widget.
- `vtkRenderWindowInteractor::Start()` first calls `Initialize()` (if not initialized) and then `StartEventLoop()`. In the base class `StartEventLoop()` has an **empty default body** (`virtual void StartEventLoop() {}`), so calling `Start()` on a custom subclass is safe: it initializes and returns without blocking.
- All VTK work happens on the main (GUI) thread; guard every adaptor entry point with the main-thread assertion macro (see "Error Handling").

### Embedding the render window into a wx window

- The drawing surface is a plain `wxPanel` (no `wxPaintDC` drawing) with `wxBG_STYLE_CUSTOM` so wxWidgets does not paint over the OpenGL content:
```cpp
SetBackgroundStyle(wxBG_STYLE_CUSTOM);
```
- On Windows, disable composited (layered) windows — required since wxWidgets 3.3 for GL content:
```cpp
#if defined(__WXMSW__)
MSWDisableComposited();
#endif
```
- Expose the native handles of the panel and its parent. On GTK the widget must be realized before its X window id is read:
```cpp
void* NativeHandle(const wxWindow* window)
{
	auto handle = window->GetHandle();
#if defined(__WXMSW__)
	return reinterpret_cast<void*>(handle);
#elif defined(__WXGTK20__)
	gtk_widget_realize(handle);
	GdkWindow* gdk = gtk_widget_get_window(GTK_WIDGET(handle));
	return reinterpret_cast<void*>(GDK_WINDOW_XID(gdk));
#else
	#error "TODO: add platform support"
#endif
}
```
- In the interactor's `Initialize()` override, associate the render window with the wx window handles **after** calling the base implementation (which sets the initialized flag, enables the interactor and triggers a first render):
```cpp
void Interactor::Initialize()
{
	Parent::Initialize();

	RenderWindow->SetWindowId(panel->NativeHandle());
	RenderWindow->SetParentId(panel->NativeParentHandle());
	RenderWindow->SetDisplayId(RenderWindow->GetGenericDisplayId());

	int* size = RenderWindow->GetSize();
	Size[0] = size[0];
	Size[1] = size[1];
}
```

### Bridging wx events into VTK

Bind the wx mouse events on the panel and translate each one into the matching VTK event. Coordinates are passed with `SetEventInformationFlipY` because VTK's origin is at the bottom-left while wxWidgets uses the top-left:

```cpp
void View::OnMouseDown(wxMouseEvent& event)
{
	interactor->SetEventInformationFlipY
	(
		event.GetX(), event.GetY(), event.ControlDown(), event.ShiftDown(), '\0', 0, nullptr
	);
	interactor->InvokeEvent(vtkCommand::LeftButtonPressEvent);
}
```
- Mapping table: `EVT_LEFT_DOWN`/`EVT_LEFT_UP` → `LeftButtonPressEvent`/`LeftButtonReleaseEvent`, `EVT_RIGHT_DOWN`/`EVT_RIGHT_UP` → `RightButtonPressEvent`/`RightButtonReleaseEvent`, `EVT_MOTION` → `MouseMoveEvent`, `EVT_ENTER_WINDOW`/`EVT_LEAVE_WINDOW` → `EnterEvent`/`LeaveEvent`.
- Mouse wheel maps the sign of `GetWheelRotation()`:
```cpp
auto command = event.GetWheelRotation() > 0 ? vtkCommand::MouseWheelForwardEvent : vtkCommand::MouseWheelBackwardEvent;
interactor->InvokeEvent(command);
```
- Never call the `LeftButtonPressEvent()`-style methods directly from the wx handler; route everything through `InvokeEvent` so the interactor style and all registered observers receive the event.

### Bridging VTK events back into wx

- Observe VTK events with a `vtkCommand` subclass that stores an owner and a member-function pointer and invokes them with `std::invoke`:
```cpp
struct GranumCommand final : vtkCommand
{
	GranumCommand(Observer* owner_, Observer::ObserverMethod method_)
	:
	owner(owner_),
	method(method_)
	{
	}

	void Execute(vtkObject*, unsigned long, void*) override
	{
		std::invoke(method, owner);
	}

	Observer* owner;
	Observer::ObserverMethod method;
};
```
- Register/unregister symmetrically; `AddObserver` returns a tag that must be passed to `RemoveObserver` in the destructor:
```cpp
tag = style->AddObserver(vtkCommand::RightButtonPressEvent, command);
// ...
if (tag != 0)
{
	if (auto style = interactor ? interactor->GetInteractorStyle() : nullptr)
	{
		style->RemoveObserver(tag);
	}
}
```
- **To re-enter the wx event system from a VTK callback**, build a wx event object and deliver it through the widget/event bus: `ProcessWindowEvent` for synchronous delivery, `AddPendingEvent` + `ProcessPendingEvents` for queued delivery. Never touch wx UI directly from a VTK callback; VTK callbacks fire on the main thread inside wx handlers, so delivery is safe.
- Prefer subclassing `vtkCommand` over `vtkCallbackCommand` whenever the callback needs object state; use `vtkCallbackCommand` + `SetCallback`/`ClientData` only for stateless glue.

### Rendering discipline: defer to idle

- **The paint handler does not draw.** `wxEVT_PAINT` only marks the view dirty; the actual `Render()` happens later, on idle. This keeps VTK from rendering mid-event (partial/flickering frames):
```cpp
void View::OnRender(wxPaintEvent&)
{
	outdated_view = true;
}
```
- `wxEVT_SIZE` forwards the new size to the interactor and invalidates the model-dependent content:
```cpp
void View::OnResize(wxSizeEvent& event)
{
	interactor->UpdateSize(event.GetSize().GetWidth(), event.GetSize().GetHeight());
	outdated_model = true;
	Refresh();
}
```
- `wxIdleEvent` is the render driver: rebuild the scene if the model is outdated, broadcast camera changes, then render inside an `inside_idle` gate. If the view needs continuous redraws (animation), call `event.RequestMore()` to keep idle events flowing:
```cpp
void View::OnIdle(wxIdleEvent& event)
{
	event.Skip();

	if (outdated_model || outdated_view)
	{
		if (outdated_model)
		{
			ForceRender(); // rebuild actors from the model
		}
		inside_idle = true;
		RenderFrame();    // render_window->Render()
		inside_idle = false;
	}
}
```
- **Gate `Interactor::Render()`**: VTK may call `Render()` from within interactor-style processing (e.g. during a mouse handler). Override it to forward to the base only while the idle pass is active, so no frame is produced outside the controlled render phase:
```cpp
void Interactor::Render()
{
	GRANUM_ENSURE_MAIN_THREAD();

	if (!panel->inside_idle)
	{
		return;
	}
	Parent::Render();
}
```
- `vtkRenderWindow::Render()` must be called from the GUI thread and is synchronous. When the scene is mutated from the main thread while a render may still be in flight, wait for completion first: `render_window->WaitForCompletion();`.

### Timers (VTK ↔ wxTimer)

- VTK asks for timers via `InternalCreateTimer`/`InternalDestroyTimer`. Back them with per-id `wxTimer` objects owned by the interactor and keyed by the wx timer id:
```cpp
int Interactor::InternalCreateTimer(int timerId, int timerType, unsigned long duration)
{
	auto timer = std::make_unique<wxTimer>(panel);

	auto result = timer->Start(duration, timerType == OneShotTimer);
	if (!result)
	{
		WARNING_MESSAGE("Interactor::InternalCreateTimer(): cannot create timer ({} ms, type = {}).", duration, timerType);
	}

	auto platform_id = timer->GetId();
	timers[platform_id] = std::move(timer);
	return platform_id;
}

int Interactor::InternalDestroyTimer(int platform_timer_id)
{
	auto it = timers.find(platform_timer_id);
	if (it == timers.end())
	{
		WARNING_MESSAGE("Interactor::InternalDestroyTimer(): timer '{}' not found.", platform_timer_id);
		return 0;
	}
	timers.erase(it);
	return 1;
}
```
- The panel binds `wxEVT_TIMER` to the interactor in its constructor (and unbinds it in the destructor); the handler forwards the timer id into VTK:
```cpp
void Interactor::OnTimer(wxTimerEvent& event)
{
	int timer_id = event.GetTimer().GetId();
	InvokeEvent(vtkCommand::TimerEvent, &timer_id);
}
```
- The `timerType` argument is `vtkRenderWindowInteractor::OneShotTimer` or `vtkRenderWindowInteractor::RepeatingTimer`; the wx `Start(duration, one_shot)` flag maps them 1:1.

### Ownership and lifecycle

- Use VTK's own smart pointers: `vtkSmartPointer`/`vtkNew` for the renderer, render window and interactor; `vtkWeakPointer` for the model-side reference to the render window (breaks the ownership cycle).
- A custom interactor subclass is registered with `interactor.TakeReference(new Interactor(...))`; it is then managed like any other vtk object.
- Creation order: render window → interactor (with style) → renderer → add widgets → render → `Start()`:
```cpp
render_window = vtkSmartPointer<vtkRenderWindow>::New();
interactor.TakeReference(new Interactor(this));
interactor->SetInteractorStyle(model_view->InteractorStyle());
interactor->SetRenderWindow(render_window);
renderer = model_view->ResetRenderer();
render_window->AddRenderer(renderer);
renderer->ResetCamera();
AddWidgets(model_view, renderer, interactor);
render_window->Render();
interactor->Start();
```
- Destruction order mirrors creation, and wx bindings are removed first:
  1. unbind every `wxEVT_*` and app-level event (mirror of the constructor binds);
  2. destroy the VTK observer (removes its `vtkCommand` and calls `RemoveObserver`);
  3. `render_window->RemoveRenderer(renderer)`, clear the model weak pointer;
  4. reset the vtk smart pointers (`renderer = {}; interactor = {}; render_window = {};`).

### Build system

- Find VTK with the required modules and OpenGL:
```cmake
find_package(OpenGL REQUIRED)
find_package(VTK COMPONENTS
    CommonColor
    CommonCore
    CommonDataModel
    FiltersExtraction
    FiltersGeometry
    FiltersSources
    InteractionStyle
    InteractionWidgets
    RenderingAnnotation
    RenderingContextOpenGL2
    RenderingCore
    RenderingFreeType
    RenderingGL2PSOpenGL2
    RenderingOpenGL2
)
```
- **`vtk_module_autoinit` is mandatory** for static builds: it registers the OpenGL backend factories; without it the project compiles but renders nothing:
```cmake
vtk_module_autoinit(TARGETS <app> MODULES ${VTK_LIBRARIES})
```
- Link the `VTK::*` targets and `OpenGL::GL`.

### Pitfalls / checklist

- Never create a platform interactor; never let VTK run its own event loop.
- The paint handler must not render — only mark the view dirty.
- Do not call `Render()` directly from mouse/timer handlers; route through the idle gate.
- On Windows set `MSWDisableComposited()` and `wxBG_STYLE_CUSTOM`; on GTK realize the widget before reading the X window id.
- Keep every VTK and wx call on the main thread; guard adaptor entry points with the main-thread assertion.
- Mirror every `Bind`/`AddObserver` with `Unbind`/`RemoveObserver` in the destructor.
- Remember `vtk_module_autoinit`, otherwise the OpenGL backend is missing and the window stays empty.

### Example

Skeleton of a wx panel hosting a VTK render window with idle-driven rendering and wx↔VTK event translation:

```cpp
/*! \file Viewport.hpp
*   \brief wxPanel hosting a vtkRenderWindow with idle-driven rendering.
*/

#pragma once

#include <wx/panel.h>
#include <wx/timer.h>

#include <vtkNew.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkSmartPointer.h>

#include <memory>
#include <unordered_map>

namespace app::ui
{

/*****************************************************************************/

class Viewport;

/*****************************************************************************/

class Interactor : public vtkRenderWindowInteractor
{
	public:

	using Parent = vtkRenderWindowInteractor;
	using TimerPointer = std::unique_ptr<wxTimer>;
	using Timers = std::unordered_map<int, TimerPointer>;

	explicit Interactor(Viewport* viewport_);

	~Interactor() override;

	void Initialize() override;

	void UpdateSize(int w, int h) override;

	void Render() override;

	int InternalCreateTimer(int timerId, int timerType, unsigned long duration) override;

	int InternalDestroyTimer(int platform_timer_id) override;

	void OnTimer(wxTimerEvent& event);

	Viewport* viewport; //!< wx widget used as the GL surface

	Timers timers; //!< set of wx timer backends, asked by VTK
};

/*****************************************************************************/

class Viewport : public wxPanel
{
	public:

	using Parent = wxPanel;
	using InteractorPointer = vtkSmartPointer<vtkRenderWindowInteractor>;

	explicit Viewport(wxWindow* parent);

	void OnRender(wxPaintEvent&);

	void OnResize(wxSizeEvent&);

	void OnMouse(wxMouseEvent& event);

	void OnIdle(wxIdleEvent& event);

	vtkNew<vtkRenderWindow> render_window; //!< VTK render window

	InteractorPointer interactor; //!< VTK interactor

	bool inside_idle = false; //!< true only during the idle render pass

	bool outdated = true; //!< view needs a new frame
};

/*****************************************************************************/

} // namespace app::ui
```

```cpp
/*! \file Viewport.cpp
*   \brief Implementation of the VTK viewport.
*/

#include "Viewport.hpp"

using namespace app::ui;

/*****************************************************************************/

Interactor::Interactor(Viewport* viewport_): viewport(viewport_)
{
	viewport->Bind(wxEVT_TIMER, &Interactor::OnTimer, this);
}

/*****************************************************************************/

Interactor::~Interactor()
{
	viewport->Unbind(wxEVT_TIMER, &Interactor::OnTimer, this);
}

/*****************************************************************************/

void Interactor::Initialize()
{
	Parent::Initialize();

	RenderWindow->SetWindowId(viewport->NativeHandle());
	RenderWindow->SetParentId(viewport->NativeParentHandle());
	RenderWindow->SetDisplayId(RenderWindow->GetGenericDisplayId());

	int* size = RenderWindow->GetSize();
	Size[0] = size[0];
	Size[1] = size[1];
}

/*****************************************************************************/

void Interactor::UpdateSize(int w, int h)
{
	if (w != Size[0] || h != Size[1])
	{
		Size[0] = w;
		Size[1] = h;
		RenderWindow->SetSize(w, h);
	}
}

/*****************************************************************************/

void Interactor::Render()
{
	if (!viewport->inside_idle)
	{
		return;
	}
	Parent::Render();
}

/*****************************************************************************/

int Interactor::InternalCreateTimer(int timerId, int timerType, unsigned long duration)
{
	auto timer = std::make_unique<wxTimer>(viewport);
	if (!timer->Start(duration, timerType == OneShotTimer))
	{
		return 0;
	}
	auto platform_id = timer->GetId();
	timers[platform_id] = std::move(timer);
	return platform_id;
}

/*****************************************************************************/

int Interactor::InternalDestroyTimer(int platform_timer_id)
{
	return timers.erase(platform_timer_id) > 0 ? 1 : 0;
}

/*****************************************************************************/

void Interactor::OnTimer(wxTimerEvent& event)
{
	int timer_id = event.GetTimer().GetId();
	InvokeEvent(vtkCommand::TimerEvent, &timer_id);
}

/*****************************************************************************/

Viewport::Viewport(wxWindow* parent): Parent(parent)
{
	SetBackgroundStyle(wxBG_STYLE_CUSTOM);
#if defined(__WXMSW__)
	MSWDisableComposited();
#endif

	interactor.TakeReference(new Interactor(this));
	interactor->SetRenderWindow(render_window);
	interactor->Start();

	Bind(wxEVT_PAINT, &Viewport::OnRender, this);
	Bind(wxEVT_SIZE, &Viewport::OnResize, this);
	Bind(wxEVT_MOTION, &Viewport::OnMouse, this);
	wxGetApp().Bind(wxEVT_IDLE, &Viewport::OnIdle, this);
}

/*****************************************************************************/

void Viewport::OnRender(wxPaintEvent&)
{
	outdated = true; // actual rendering is deferred to the idle pass
}

/*****************************************************************************/

void Viewport::OnResize(wxSizeEvent& event)
{
	interactor->UpdateSize(event.GetSize().GetWidth(), event.GetSize().GetHeight());
	outdated = true;
	Refresh();
}

/*****************************************************************************/

void Viewport::OnMouse(wxMouseEvent& event)
{
	interactor->SetEventInformationFlipY
	(
		event.GetX(), event.GetY(), event.ControlDown(), event.ShiftDown(), '\0', 0, nullptr
	);
	interactor->InvokeEvent(vtkCommand::MouseMoveEvent);
}

/*****************************************************************************/

void Viewport::OnIdle(wxIdleEvent& event)
{
	event.Skip();

	if (outdated)
	{
		inside_idle = true;
		render_window->Render();
		inside_idle = false;
		outdated = false;
	}
}

/*****************************************************************************/

## Events

### Custom event classes

Custom application events derive from `wxEvent` (no window) or `wxCommandEvent` (window-originated):

- constructor takes `wxEventType` + `winid` (use `wxID_ANY` when the source is not a window) + payload parameters; delegate to `wxEvent(winid, eventType)` or `using Parent` constructor;
- payload is stored in a data member and exposed via typed accessors;
- `Clone()` is overridden and re-invokes the constructor with `GetEventType()` / `GetId()`;

```cpp
// Events.hpp
class AppConfigChangedEvent : public wxEvent
{
	public:
	AppConfigChangedEvent(wxEventType eventType, int winid, ConfigPointer previous);
	wxEvent* Clone() const override;
	const Config& Previous() const;
	private:
	ConfigPointer previous; //!< previous configuration
};

// Events.cpp
AppConfigChangedEvent::AppConfigChangedEvent
(
	wxEventType eventType,
	int winid,
	ConfigPointer previous_
):
	wxEvent(winid, eventType),
	previous{previous_}
{
}

wxEvent* AppConfigChangedEvent::Clone() const
{
	return new AppConfigChangedEvent(GetEventType(), GetId(), previous);
}
```

### Event type declaration/definition split

Declare all event types in the header (single block), define them in one block in the `.cpp`:

```cpp
// Events.hpp
wxDECLARE_EVENT(APP_CONFIG_CHANGED, AppConfigChangedEvent);
wxDECLARE_EVENT(MODEL_CHANGED, UpdateModelEvent);
wxDECLARE_EVENT(SELECT_ITEM, NodeEvent);

// Events.cpp (single block)
wxDEFINE_EVENT(APP_CONFIG_CHANGED, AppConfigChangedEvent);
wxDEFINE_EVENT(MODEL_CHANGED, UpdateModelEvent);
wxDEFINE_EVENT(SELECT_ITEM, NodeEvent);
```

### Event bus

Application-level events are broadcast via the wxApp instance:

- subscribe in the constructor, **mirror every `Bind` with `Unbind` in the destructor**:
```cpp
auto& app = wxGetApp();
app.Bind(APP_CONFIG_CHANGED, &Panel::OnConfigChanged, this);
app.Bind(MODEL_CHANGED, &Panel::OnModelChanged, this);

Panel::~Panel()
{
	auto& app = wxGetApp();
	app.Unbind(APP_CONFIG_CHANGED, &Panel::OnConfigChanged, this);
	app.Unbind(MODEL_CHANGED, &Panel::OnModelChanged, this);
}
```
- local widget events use `Bind(wxEVT_..., &Panel::OnXxx, this)` directly;
- handlers that want the event to continue to other handlers call `event.Skip()`.

### Emission

Create the event, queue it, process synchronously, then log the execution time:

```cpp
UpdateModelEvent event(MODEL_CHANGED, reasons, enable_selection, sender_id);
AddPendingEvent(event);
ProcessPendingEvents();
DEBUG_MESSAGE("Model update event has been emitted ({:.0f} ms)", exec_time.count());
```

Event payloads that describe several possible reasons use a bitmask (`std::uint32_t`):

```cpp
enum Reason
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

### Command IDs

Application-wide command IDs are plain (unscoped) integer enums with **sequential ranges chained from `wxID_HIGHEST`**, each range with explicit `Min`/`Max` markers, and a reserved dynamic range for runtime-created IDs:

```cpp
// Commands.hpp
enum MovablePanels
{
	ID_Panel_Min = wxID_HIGHEST + 1,
	ID_Tree_Panel = ID_Panel_Min,
	ID_Content_Panel,
	ID_Log_Panel,
	ID_Doc_Panel,
	ID_Panel_Max = ID_Doc_Panel
};

enum ToolBarActions
{
	ID_RUN = ID_Panel_Max + 1,
	ID_REFRESH,
	ID_PanelsVisibility,
	ID_BugReport,
	ID_ToolbarAction_Highest = ID_BugReport
};

enum QueryType
{
	ID_Query_Vertex = ID_ToolbarAction_Highest + 1,
	ID_Query_Edge,
	// Used for dynamically created tool menus:
	ID_Query_Dynamic_Start,
	ID_Query_Dynamic_End = ID_Query_Dynamic_Start + 1024,
	ID_QueryType_Highest = ID_Query_Dynamic_End
};
```

## Ownership

- **wxWidgets owns its children**: child widgets are stored as raw pointers; document such members explicitly:
```cpp
Grid* grid; //!< property grid
// Destroyed by wx:
```
- Model elements, preferences and tree nodes use `std::shared_ptr`; commands, context menus and owned dialogs use `std::unique_ptr`.
- `wxEvent::Clone()` returns a raw `new` — wxWidgets owns/copies events.
- Third-party scene libraries keep their own smart pointers: OCCT uses `Handle(...)`, VTK uses `vtkSmartPointer`; use them as-is.
- Model node hierarchies that need to re-acquire ownership derive from `std::enable_shared_from_this<Node>` and use `shared_from_this()`.

## Error Handling

- **Classify every caught exception** with a single rethrow-inspecting helper (`InspectCurrentException()`-style):
```cpp
try { throw; } // rethrow the current exception
catch (const UserException& ex) { return {ex.what(), std::string(ex.traces()), true}; }
catch (const CodeException& ex) { return {ex.what(), std::string(ex.traces()), false}; }
catch (const Standard_Failure& ex) // third-party failure
{
	return {std::format("{}:{}", ex.DynamicType()->Name(), ex.GetMessageString()), "", false};
}
catch (const std::exception& ex) { return {ex.what(), "", false}; }
catch (...) { return {"unknown exception caught", "", false}; }
```
- **Policy on exceptions in the main loop**:
  - `UserException` → log and continue (user error, never crash);
  - `CodeException` → raise an `InternalExceptionEvent`; the dialog offers Save-and-Exit / Save-and-Continue / Send-Bugreport;
  - foreign exceptions → treated as code errors.
- **Re-entrancy guard**: a static counter is incremented in the internal-exception event constructor and decremented in its destructor; if an exception arrives while the counter is non-zero, the program terminates:
```cpp
InternalExceptionEvent::InternalExceptionEvent(...):
	Parent(winid, eventType),
	details{details_}
{
	// Let's prevent another InternalExceptionEvent rising
	++wxGetApp().internal_exception_counter;
}

InternalExceptionEvent::~InternalExceptionEvent()
{
	// Let's allow another InternalExceptionEvent rising
	--wxGetApp().internal_exception_counter;
}
```
- Fatal unhandled exceptions show a `wxMessageDialog` and terminate the program.
- **Main-thread guard**: every non-main-thread call is guarded by a macro that wraps a `CODE_ASSERT` in try/catch so backtraces can be logged instead of crashing:
```cpp
#define GRANUM_ENSURE_MAIN_THREAD() \
wxGetApp().EnsureMainThread(__FILE__, __LINE__)

void Granum::EnsureMainThread(const char* file, int line_no) const
{
	// Try/catch of exception is needed to generate backtraces:
	try { CODE_ASSERT(std::this_thread::get_id() == main_thread_id); }
	catch (CodeException& ex)
	{
		WARNING_MESSAGE("Attempt to call from non-main thread ({}:{}):\n{}.", file, line_no, ex.traces());
	}
}
```
- User-facing status goes through the status bar: `SetInformation(...)` / `SetError(...)`.
- Defensive fallback in constructors instead of throwing: collect error strings, log `CRITICAL_MESSAGE`, set a default state.

## Strings, i18n and Markup

- **i18n markers**: every user-visible string is wrapped in `_("...")`; translation catalogs are extracted with `xgettext --keyword=_` into `resources/language/*.pot` → `.po` → `.mo`.
- When a locale table must also be visible to the pot extractor, temporarily redefine the macro in the `.cpp`:
```cpp
#undef _
#define _(X) (X) // for the pot extractor
// ... locale table strings ...
#undef _
#define _(X) wxGetTranslation(X)
```
- `std::format` is used pervasively; user types get custom `std::formatter` specializations.
- **Markup safety**: markup strings are a distinct `struct Markup : wxString` so a plain string cannot be passed where markup is expected; `MakeMarkup` escapes special symbols (`& ' " < >`) and formats:
```cpp
struct Markup : wxString {};

// MakeMarkup("Value <b>{}:</b>", name) — escaping done for you
```
- String helpers: `std::vector<wxString> FromUTF8(const std::vector<std::string>&)`, `std::optional<double> StringToDouble(const std::string&)`, `wxBitmapBundle ChangeColor(const wxBitmapBundle&, const wxColour&)`, `int RowHeight(wxDataViewCtrl*)`, `void SetFontRecursively(wxWindow*, const wxFont&)`.
- Text input validation via a `wxValidator` subclass with a static predicate: `static bool IsValid(const wxChar& character)`.

## Central Headers

Four headers at the `src/` root centralize shared GUI-wide definitions:

- `Constants.hpp` — application-wide `static constexpr` constants:
```cpp
static constexpr std::int32_t PREFERENCES_VERSION = 1;
static constexpr long TOOLBAR_STYLE = wxTB_HORIZONTAL | wxTB_FLAT;
static constexpr int OPERATION_POLL_INTERVAL = 100; // ms
```
- `Commands.hpp` — wx command ID enums (see "Command IDs").
- `Drawings.hpp` — shared drawing palette:
```cpp
struct Palette
{
	wxPen pen; //!< pen for painting
	wxBrush brush; //!< brush for painting
};

static const std::array<Palette, 4> PALLETTES =
{
	Palette{wxPen(wxColour(158,   7,   0)), wxBrush(wxColour(198,  17,   6))}, // red
	Palette{wxPen(wxColour( 13, 159,  24)), wxBrush(wxColour( 53, 199,  64))}, // green
	Palette{wxPen(wxColour(  7,  46, 153)), wxBrush(wxColour( 53, 132, 228))}, // blue
	Palette{wxPen(wxColour( 62,  61,  59)), wxBrush(wxColour(102, 101,  99))}, // grey
};
```
- `Events.hpp` / `Events.cpp` — custom events (see "Events").

## Build System

- wxWidgets is found in CONFIG mode with explicit components:
```cmake
find_package(wxWidgets CONFIG REQUIRED COMPONENTS core base aui richtext propgrid webview)
```
- VTK is initialized for static linking with `vtk_module_autoinit` (called once per target).
- Translation catalogs: custom target `xgettext --keyword=_` over sources, output to `resources/language/`.
- Resources live in `resources/`: `icons/`, `controls/`, `fonts/`, `language/` (`.pot`/`.po`/`.mo`), `materials/`, `palettes/`, `doc/en_GB`, `doc/ru_RU`.
- In-tree install prefix `install/` with `bin/`, `lib/`, `resources/`, `help/`; post-install scripts adjust RPATH (Perl on Linux, Python on Windows).
- Compiler flags: MSVC `/bigobj /fp:precise /Zc:preprocessor /wd4250 /wd4267 /MP`; GCC/Clang `-Wall -Wextra -Wpedantic -Werror=return-type`.

## Example

A custom panel demonstrating sizer layout, event binding, palette drawing and i18n:

```cpp
/*! \file StatusPanel.hpp
*   \brief Example of a custom wxPanel following the GUI coding rules.
*/

#pragma once

#include "Commands.hpp"
#include "Drawings.hpp"

#include <wx/panel.h>

namespace app::ui
{

/*****************************************************************************/

/*! \enum Color
*   \brief Palette colors used for drawing.
*/
enum class Color
{
	min,
	red = min,
	green,
	blue,
	grey,
	max = grey
};

/*****************************************************************************/

/*! \class StatusPanel
*   \brief Shows the current operation status.
*/
class StatusPanel final : public wxPanel
{
	public:

	using Parent = wxPanel;

	/*!
	*  \brief Class constructor.
	*  \param parent parent window
	*/
	explicit StatusPanel(wxWindow* parent);

	/*!
	*  \brief Class destructor.
	*  \param none
	*  \return none
	*/
	~StatusPanel() override;

	private:

	/*! \brief Handle the status update event. */
	void OnStatusChanged(wxCommandEvent& event);

	/*!
	*  \brief Paint the panel.
	*  \param event paint event
	*/
	void OnPaint(wxPaintEvent& event);

	int fillness; //!< current fill level in percent
};

/*****************************************************************************/

} // namespace
```

```cpp
/*! \file StatusPanel.cpp
*   \brief Implementation of the status panel.
*/

#include "StatusPanel.hpp"

#include "Events.hpp"

using namespace app::ui;

/*****************************************************************************/

StatusPanel::StatusPanel(wxWindow* parent):
	Parent(parent),
	fillness(0)
{
	Bind(wxEVT_PAINT, &StatusPanel::OnPaint, this);
	wxGetApp().Bind(STATUS_CHANGED, &StatusPanel::OnStatusChanged, this);
}

/*****************************************************************************/

StatusPanel::~StatusPanel()
{
	wxGetApp().Unbind(STATUS_CHANGED, &StatusPanel::OnStatusChanged, this);
}

/*****************************************************************************/

void StatusPanel::OnStatusChanged(wxCommandEvent& event)
{
	fillness = event.GetInt();
	Refresh();
}

/*****************************************************************************/

void StatusPanel::OnPaint(wxPaintEvent&)
{
	wxPaintDC dc(this);

	// Draw the fill level with the shared palette
	auto color = static_cast<int>(Color::green);
	dc.SetPen(PALLETTES[color].pen);
	dc.SetBrush(PALLETTES[color].brush);

	auto rect = GetClientRect();
	rect.width = rect.width * fillness / 100;

	dc.DrawRectangle(rect);
}
```