#include "schrodinger/sketcher/widget/blankable_spin_box.h"

#include <algorithm>

#include <fmt/format.h>

#include <QLineEdit>
#include <QString>
#include <QStyle>
#include <QStyleOptionSpinBox>
#include <QToolButton>

#include <schrodinger/sketcher/molviewer/constants.h>

namespace schrodinger
{
namespace sketcher
{

/**
 * Create and return a style sheet that adds a right margin large enough to fit
 * a clear button
 * @param style The style of the widget that this style sheet is for. This is
 * needed to fetch the size of the clear button.
 */
static QString
get_style_sheet_to_make_space_for_clear_btn(const QStyle* const style)
{
    auto space_for_icon =
        style->pixelMetric(QStyle::PM_LineEditIconSize) +
        style->pixelMetric(QStyle::PM_LayoutHorizontalSpacing);
    auto style_sheet =
        fmt::format("QLineEdit {{ padding-right: {}px; }}", space_for_icon);
    return QString::fromStdString(style_sheet);
}

BlankableSpinBox::BlankableSpinBox(QWidget* parent) : QSpinBox(parent)
{

    m_clear_btn = new QToolButton(this);
#ifdef EMSCRIPTEN
    // Adding an icon to this button in a WASM build causes the QApplication to
    // crash when the button is shown, so we use the letter X instead. See
    // SKETCH-2310 for more info.
    m_clear_btn->setText("X");
#else
    m_clear_btn->setIcon(QIcon(LINE_EDIT_CLEAR_ICON_PATH));
#endif
    m_clear_btn->setCursor(Qt::ArrowCursor);

    updateClearButtonVisibility();
    connect(m_clear_btn, &QToolButton::clicked, this, &QSpinBox::clear);
    connect(this, &QSpinBox::textChanged, this,
            &BlankableSpinBox::updateClearButtonVisibility);
    auto line_edit_style_sheet =
        get_style_sheet_to_make_space_for_clear_btn(style());
    lineEdit()->setStyleSheet(line_edit_style_sheet);
}

int BlankableSpinBox::minimum() const
{
    return QSpinBox::minimum() + 1;
}

int BlankableSpinBox::blankValue() const
{
    return QSpinBox::minimum();
}

void BlankableSpinBox::setMinimum(int minimum)
{
    QSpinBox::setMinimum(minimum - 1);
    updateClearButtonVisibility();
}

void BlankableSpinBox::setRange(int minimum, int maximum)
{
    QSpinBox::setRange(minimum - 1, maximum);
    updateClearButtonVisibility();
}

std::optional<int> BlankableSpinBox::optionalValue() const
{
    auto value = QSpinBox::value();
    if (value == blankValue()) {
        return std::nullopt;
    }
    return value;
}

void BlankableSpinBox::setOptionalValue(
    const std::optional<int>& optional_value)
{
    if (optional_value.has_value()) {
        setValue(*optional_value);
    } else {
        setValue(blankValue());
    }
    updateClearButtonVisibility();
}

void BlankableSpinBox::updateClearButtonVisibility()
{
    m_clear_btn->setVisible(value() != blankValue());
}

void BlankableSpinBox::resizeEvent(QResizeEvent* event)
{
    QSpinBox::resizeEvent(event);
    QStyleOptionSpinBox opt;
    initStyleOption(&opt);
    // The edit field excludes both arrows, regardless of their arrangement.
    auto edit_rect = style()->subControlRect(QStyle::CC_SpinBox, &opt,
                                             QStyle::SC_SpinBoxEditField, this);
    auto size_hint = m_clear_btn->sizeHint();
    auto x = edit_rect.right() + 1 - size_hint.width();
    auto y = edit_rect.top() + (edit_rect.height() - size_hint.height()) / 2;
    m_clear_btn->move(x, y);
}

QString BlankableSpinBox::textFromValue(int value) const
{
    if (value == blankValue()) {
        return "";
    }
    return QSpinBox::textFromValue(value);
}

int BlankableSpinBox::valueFromText(const QString& text) const
{
    if (text.isEmpty()) {
        return blankValue();
    }
    return QSpinBox::valueFromText(text);
}

void BlankableSpinBox::stepBy(int steps)
{
    if (value() == blankValue()) {
        // start from zero, or from the closest value to zero if zero is out of
        // range
        setValue(std::clamp(0, minimum(), maximum()));
        if (steps >= -1 && steps <= 1) {
            // if the user wanted to do a single step, then leave the value at
            // the starting value
            return;
        }
    }
    QSpinBox::stepBy(steps);
}

QValidator::State BlankableSpinBox::validate(QString& input, int& pos) const
{
    if (input.isEmpty()) {
        return QValidator::Acceptable;
    }
    return QSpinBox::validate(input, pos);
}

QAbstractSpinBox::StepEnabled BlankableSpinBox::stepEnabled() const
{
    auto value = QSpinBox::value();
    if (value == blankValue()) {
        return QSpinBox::StepUpEnabled | QSpinBox::StepDownEnabled;
    } else if (value == minimum()) {
        return QSpinBox::StepUpEnabled;
    }
    return QSpinBox::stepEnabled();
}

UnblankableSpinBox::UnblankableSpinBox(QWidget* parent) : QSpinBox(parent)
{
    auto line_edit_style_sheet =
        get_style_sheet_to_make_space_for_clear_btn(style());
    lineEdit()->setStyleSheet(line_edit_style_sheet);
}

} // namespace sketcher
} // namespace schrodinger
