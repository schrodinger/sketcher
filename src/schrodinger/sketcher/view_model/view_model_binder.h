#pragma once

#include <functional>
#include <map>
#include <optional>
#include <string>
#include <vector>

#include <QAbstractButton>
#include <QButtonGroup>
#include <QComboBox>
#include <QLabel>
#include <QLineEdit>
#include <QObject>
#include <QSignalBlocker>
#include <QSpinBox>
#include <QStackedWidget>
#include <QString>
#include <QTabWidget>
#include <QValidator>
#include <QVariant>
#include <QWidget>

#include <boost/signals2/connection.hpp>

#include "schrodinger/sketcher/view_model/abstract_view_model.h"
#include "schrodinger/sketcher/widget/blankable_spin_box.h"

namespace schrodinger
{
namespace sketcher
{

/**
 * A QValidator that delegates validation to a callback, which allows ViewModel
 * text validation to be used by a line edit
 */
class CallbackValidator : public QValidator
{
  public:
    using Callback = std::function<ValidationState(const std::string&)>;

    CallbackValidator(const Callback& callback, QObject* parent = nullptr) :
        QValidator(parent),
        m_callback(callback)
    {
    }

    QValidator::State validate(QString& input, int& pos) const override
    {
        switch (m_callback(input.toStdString())) {
            case ValidationState::INVALID:
                return QValidator::Invalid;
            case ValidationState::INTERMEDIATE:
                return QValidator::Intermediate;
            case ValidationState::ACCEPTABLE:
                return QValidator::Acceptable;
        }
        return QValidator::Invalid;
    }

  protected:
    Callback m_callback;
};

/**
 * Connects Qt widgets to the fields of an AbstractViewModel. Each bind method:
 *   - immediately updates the widget to match the field's current state
 *   - updates the widget whenever the ViewModel emits fieldChanged for the
 *     field
 *   - for input widgets, passes user edits to the ViewModel's setValue method
 *
 * All binders update the enabled state, visible state, and tooltip of the
 * widget. If a label is given, the label's enabled state and tooltip will match
 * the widget's.
 *
 * Most widgets are updated with their signals blocked, so updates from the
 * ViewModel aren't echoed back to the ViewModel. Line edits are the exception:
 * QLineEdit shows and hides its clear button in response to its own
 * textChanged signal, so blocking that signal would leave the clear button out
 * of sync with the text. The resulting call to setValue is harmless since the
 * ViewModel ignores values that match the field's current value.
 *
 * Lifetime requirements:
 *   - The binder must not outlive the ViewModel, since the binder holds a raw
 *     pointer to it.
 *   - The bound widgets (and labels) must outlive the binder, or at least no
 *     bound field may change after the widgets are destroyed. Updates are
 *     applied through raw widget pointers whenever the ViewModel emits
 *     fieldChanged, so a field change after a widget is destroyed would
 *     access freed memory.
 * All Qt and ViewModel connections are broken when the binder is destroyed,
 * so neither the widgets nor the ViewModel will call into a destroyed binder.
 *
 * @tparam TField The enum class used to identify the ViewModel's fields
 */
template <typename TField> class ViewModelBinder
{
  public:
    explicit ViewModelBinder(AbstractViewModel<TField>* const view_model) :
        m_view_model(view_model)
    {
        m_connection = m_view_model->fieldChanged.connect(
            [this](const TField field) { applyField(field); });
    }

    ViewModelBinder(const ViewModelBinder&) = delete;
    ViewModelBinder& operator=(const ViewModelBinder&) = delete;

    /**
     * Bind a line edit to a std::string field. The line edit will use the
     * ViewModel's validateText method as its validator.
     */
    void bind(const TField field, QLineEdit* const line_edit,
              QLabel* const label = nullptr)
    {
        auto* view_model = m_view_model;
        auto validate = [view_model, field](const std::string& text) {
            return view_model->validateText(field, text);
        };
        // parent the validator to the context object so that the validator
        // can't be used after the ViewModel is destroyed
        line_edit->setValidator(new CallbackValidator(validate, &m_context));
        auto applier = [line_edit, label](const FieldState& state) {
            // Note that we intentionally don't block signals here. QLineEdit
            // uses its own textChanged signal to show and hide the clear
            // button, and the setValue call that textChanged triggers is a
            // no-op since the text will match the field's value.
            applyWidgetState(line_edit, state, label);
            auto text =
                QString::fromStdString(std::get<std::string>(state.value));
            // avoid calling setText unnecessarily, since it resets the cursor
            // position and the undo history
            if (line_edit->text() != text) {
                line_edit->setText(text);
            }
        };
        addApplier(field, {line_edit, label}, applier);
        QObject::connect(line_edit, &QLineEdit::textChanged, &m_context,
                         [view_model, field](const QString& text) {
                             view_model->setValue(field, text.toStdString());
                         });
    }

    /**
     * Bind a spin box to an int field
     */
    void bind(const TField field, QSpinBox* const spin_box,
              QLabel* const label = nullptr)
    {
        auto applier = [spin_box, label](const FieldState& state) {
            QSignalBlocker blocker(spin_box);
            applyWidgetState(spin_box, state, label);
            applyRange(spin_box, state);
            auto value = std::get<int>(state.value);
            if (spin_box->value() != value) {
                spin_box->setValue(value);
            }
        };
        addApplier(field, {spin_box, label}, applier);
        auto* view_model = m_view_model;
        QObject::connect(spin_box, &QSpinBox::valueChanged, &m_context,
                         [view_model, field](const int value) {
                             view_model->setValue(field, value);
                         });
    }

    /**
     * Bind a blankable spin box to a std::optional<int> field
     */
    void bind(const TField field, BlankableSpinBox* const spin_box,
              QLabel* const label = nullptr)
    {
        auto applier = [spin_box, label](const FieldState& state) {
            QSignalBlocker blocker(spin_box);
            applyWidgetState(spin_box, state, label);
            applyRange(spin_box, state);
            auto value = std::get<std::optional<int>>(state.value);
            if (spin_box->optionalValue() != value) {
                spin_box->setOptionalValue(value);
            }
        };
        addApplier(field, {spin_box, label}, applier);
        auto* view_model = m_view_model;
        QObject::connect(spin_box, &QSpinBox::valueChanged, &m_context,
                         [view_model, field, spin_box]() {
                             view_model->setValue(field,
                                                  spin_box->optionalValue());
                         });
    }

    /**
     * Bind a combo box to an int field with choices. The combo box will be
     * populated using the field's choices, including any per-choice tooltips.
     */
    void bind(const TField field, QComboBox* const combo,
              QLabel* const label = nullptr)
    {
        auto applier = [combo, label](const FieldState& state) {
            QSignalBlocker blocker(combo);
            applyWidgetState(combo, state, label);
            if (!comboMatchesChoices(combo, state.choices)) {
                combo->clear();
                for (const auto& choice : state.choices) {
                    combo->addItem(QString::fromStdString(choice.label),
                                   choice.value);
                    if (!choice.tooltip.empty()) {
                        combo->setItemData(
                            combo->count() - 1,
                            QString::fromStdString(choice.tooltip),
                            Qt::ToolTipRole);
                    }
                }
            }
            combo->setCurrentIndex(combo->findData(std::get<int>(state.value)));
        };
        addApplier(field, {combo, label}, applier);
        auto* view_model = m_view_model;
        QObject::connect(combo, &QComboBox::currentIndexChanged, &m_context,
                         [view_model, field, combo](const int index) {
                             if (index >= 0) {
                                 view_model->setValue(
                                     field, combo->itemData(index).toInt());
                             }
                         });
    }

    /**
     * Bind a group of radio buttons to an int field with choices. The ID of
     * each button in the group must be set to the value of the corresponding
     * choice. Each button's tooltip will be set to its choice's tooltip, or to
     * the field's tooltip if the choice doesn't have one.
     */
    void bind(const TField field, QButtonGroup* const group)
    {
        auto buttons = group->buttons();
        auto applier = [group](const FieldState& state) {
            for (auto* button : group->buttons()) {
                QSignalBlocker blocker(button);
                applyWidgetState(button, state, nullptr);
                auto id = group->id(button);
                for (const auto& choice : state.choices) {
                    if (choice.value == id && !choice.tooltip.empty()) {
                        button->setToolTip(
                            QString::fromStdString(choice.tooltip));
                    }
                }
            }
            auto* button = group->button(std::get<int>(state.value));
            if (button != nullptr && !button->isChecked()) {
                QSignalBlocker blocker(button);
                button->setChecked(true);
            }
        };
        addApplier(field, {buttons.begin(), buttons.end()}, applier);
        auto* view_model = m_view_model;
        QObject::connect(group, &QButtonGroup::idClicked, &m_context,
                         [view_model, field](const int id) {
                             view_model->setValue(field, id);
                         });
    }

    /**
     * Show the page of a stacked widget that corresponds to the value of an
     * int field
     * @param pages A map of {field value: page to show for that value}
     */
    void bindStackedWidget(const TField field,
                           QStackedWidget* const stacked_widget,
                           const std::map<int, QWidget*>& pages)
    {
        auto applier = [stacked_widget, pages](const FieldState& state) {
            auto page = pages.find(std::get<int>(state.value));
            if (page != pages.end()) {
                stacked_widget->setCurrentWidget(page->second);
            }
        };
        addApplier(field, {}, applier);
    }

    /**
     * Bind the enabled, visible, and tooltip state of a tab to a field. The
     * field's value is ignored.
     */
    void bindTab(const TField field, QTabWidget* const tab_widget,
                 QWidget* const tab)
    {
        auto applier = [tab_widget, tab](const FieldState& state) {
            auto index = tab_widget->indexOf(tab);
            tab->setEnabled(state.enabled);
            tab_widget->setTabEnabled(index, state.enabled);
            tab_widget->setTabVisible(index, state.visible);
            tab_widget->setTabToolTip(index,
                                      QString::fromStdString(state.tooltip));
        };
        addApplier(field, {tab}, applier);
    }

    /**
     * Bind the enabled, visible, and tooltip state of any widget (e.g. a
     * button) to a field. The field's value is ignored.
     */
    void bindWidgetState(const TField field, QWidget* const widget,
                         QLabel* const label = nullptr)
    {
        auto applier = [widget, label](const FieldState& state) {
            applyWidgetState(widget, state, label);
        };
        addApplier(field, {widget, label}, applier);
    }

    /**
     * @return all widgets whose state is bound to the specified field, in the
     * order that they were bound. This includes labels, the buttons of a button
     * group, and tabs, but not stacked widgets, since bindStackedWidget only
     * changes the current page.
     */
    std::vector<QWidget*> getBoundWidgets(const TField field) const
    {
        std::vector<QWidget*> widgets;
        auto [begin, end] = m_bound_widgets.equal_range(field);
        for (auto it = begin; it != end; ++it) {
            widgets.push_back(it->second);
        }
        return widgets;
    }

  protected:
    using Applier = std::function<void(const FieldState&)>;

    AbstractViewModel<TField>* m_view_model;
    // the context object for all Qt connections, which ensures that all
    // connections are broken when the binder is destroyed
    QObject m_context;
    std::multimap<TField, Applier> m_appliers;
    // {field: widget} for every widget whose state is bound to a field
    std::multimap<TField, QWidget*> m_bound_widgets;
    boost::signals2::scoped_connection m_connection;

    /**
     * Store the applier for future updates and immediately apply the current
     * state of the field
     * @param widgets The widgets whose state the applier sets, which will be
     * returned by getBoundWidgets. Null pointers (e.g. an omitted label) are
     * ignored.
     */
    void addApplier(const TField field, const std::vector<QWidget*>& widgets,
                    const Applier& applier)
    {
        m_appliers.emplace(field, applier);
        for (auto* widget : widgets) {
            if (widget != nullptr) {
                m_bound_widgets.emplace(field, widget);
            }
        }
        applier(m_view_model->getField(field));
    }

    /**
     * Update all widgets that are bound to the specified field
     */
    void applyField(const TField field)
    {
        auto& state = m_view_model->getField(field);
        auto [begin, end] = m_appliers.equal_range(field);
        for (auto it = begin; it != end; ++it) {
            it->second(state);
        }
    }

    /**
     * Update the enabled, visible, and tooltip state of the widget and label
     */
    static void applyWidgetState(QWidget* const widget, const FieldState& state,
                                 QLabel* const label)
    {
        widget->setEnabled(state.enabled);
        // note that isHidden() only considers the widget's own visibility
        // setting, unlike isVisible(), which also considers its ancestors
        if (widget->isHidden() == state.visible) {
            widget->setVisible(state.visible);
        }
        auto tooltip = QString::fromStdString(state.tooltip);
        widget->setToolTip(tooltip);
        if (label != nullptr) {
            label->setEnabled(state.enabled);
            label->setToolTip(tooltip);
        }
    }

    /**
     * Update the range of the spin box if it differs from the field's range.
     * QSpinBox::setRange stops any auto-repeat, even if the range is
     * unchanged, so calling it unconditionally would stop auto-repeat
     * whenever the user steps the spin box (since that changes the field's
     * value, which causes the binder to reapply the field's state).
     *
     * @tparam TSpinBox QSpinBox or BlankableSpinBox. Note that QSpinBox's
     * minimum and setRange methods aren't virtual, which is why we use the
     * template here instead of simply accepting a QSpinBox argument. In order
     * to access BlankableSpinBox::minimum and BlankableSpinBox::setRange, we
     * need a BlankableSpinBox pointer, not a QSpinBox pointer that happens to
     * point to a BlankableSpinBox instance (since that would call
     * QSpinBox::minimum and QSpinBox::setRange instead).
     */
    template <typename TSpinBox>
    static void applyRange(TSpinBox* const spin_box, const FieldState& state)
    {
        if (spin_box->minimum() != state.minimum ||
            spin_box->maximum() != state.maximum) {
            spin_box->setRange(state.minimum, state.maximum);
        }
    }

    /**
     * @return whether the combo box items already match the given choices
     */
    static bool comboMatchesChoices(const QComboBox* const combo,
                                    const std::vector<Choice>& choices)
    {
        if (combo->count() != static_cast<int>(choices.size())) {
            return false;
        }
        for (int i = 0; i < combo->count(); ++i) {
            if (combo->itemData(i).toInt() != choices[i].value ||
                combo->itemText(i).toStdString() != choices[i].label ||
                combo->itemData(i, Qt::ToolTipRole).toString().toStdString() !=
                    choices[i].tooltip) {
                return false;
            }
        }
        return true;
    }
};

} // namespace sketcher
} // namespace schrodinger
