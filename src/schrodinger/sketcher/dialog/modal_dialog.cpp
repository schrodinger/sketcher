#include "schrodinger/sketcher/dialog/modal_dialog.h"

#include <QCheckBox>
#include <QComboBox>
#include <QEvent>
#include <QHideEvent>
#include <QLineEdit>
#include <QRadioButton>
#include <QScreen>
#include <QShowEvent>
#include <QSpinBox>
#include <QTimer>
#include <QVBoxLayout>
#include <QWidget>

#include "schrodinger/sketcher/sketcher_css_style.h"
#include "schrodinger/sketcher/widget/widget_utils.h"

namespace schrodinger
{
namespace sketcher
{

/**
 * Translucent widget that covers the entirety of its parent widget while it's
 * visible. Used to show that the parent widget is blocked by a modal dialog.
 */
class ModalDialogHaze : public QWidget
{
  public:
    explicit ModalDialogHaze(QWidget* parent) : QWidget(parent)
    {
        setObjectName("modal_dialog_haze");
        // required for the style sheet background to be painted on a plain
        // QWidget subclass
        setAttribute(Qt::WA_StyledBackground);
        setStyleSheet(MODAL_DIALOG_HAZE_STYLE);
        hide();
        parent->installEventFilter(this);
    }

  protected:
    void showEvent(QShowEvent* event) override
    {
        QWidget::showEvent(event);
        coverParent();
    }

    bool eventFilter(QObject* watched, QEvent* event) override
    {
        if (watched == parentWidget() && isVisible()) {
            if (event->type() == QEvent::Resize) {
                coverParent();
            } else if (event->type() == QEvent::ChildAdded) {
                // make sure that newly added children don't appear on top of
                // the haze
                raise();
            }
        }
        return QWidget::eventFilter(watched, event);
    }

  private:
    void coverParent()
    {
        setGeometry(parentWidget()->rect());
        raise();
    }
};

ModalDialog::ModalDialog(QWidget* parent, Qt::WindowFlags f) :
    QDialog(parent, f)
{
    setWindowModality(Qt::ApplicationModal);
    setAttribute(Qt::WA_DeleteOnClose, true);

    // Create a wrapper layout that holds the title bar and the dialog contents
    QVBoxLayout* wrapper_layout = new QVBoxLayout(this);
    setLayout(wrapper_layout);
    m_dlg_layout = new QVBoxLayout();
    wrapper_layout->addLayout(m_dlg_layout);

// Add a custom title bar to the dialog if we're in WASM
#ifdef __EMSCRIPTEN__
    // Remove the default title bar drawn by emscripten
    // Note: this has the side effect of removing the window's border
    setWindowFlags(Qt::FramelessWindowHint | Qt::Dialog);

    // This layout should have 0 margins for styling purposes
    wrapper_layout->setContentsMargins(0, 0, 0, 0);
    // Removing the window's border makes the dialog contents look closer
    // to the edge of the window, so we add some margins to the dialog contents
    // to compensate
    m_dlg_layout->setContentsMargins(5, 5, 5, 5);

    m_title_bar = new CustomTitleBar("Placeholder Title", this);
    wrapper_layout->insertWidget(0, m_title_bar);

    // When the window title changes, update the title bar's title
    connect(this, &QDialog::windowTitleChanged, this,
            &ModalDialog::onWindowTitleChanged);
#endif
}

ModalDialog::~ModalDialog()
{
    // the haze is owned by the hazed widget, so we have to delete it explicitly
    // (unless the hazed widget has already been destroyed)
    delete m_haze;
}

void ModalDialog::setHazedWidget(QWidget* widget)
{
    delete m_haze;
    if (widget == nullptr) {
        return;
    }
    m_haze = new ModalDialogHaze(widget);
    m_haze->setVisible(isVisible());
}

void ModalDialog::showEvent(QShowEvent* event)
{
    QDialog::showEvent(event);
    if (m_haze != nullptr) {
        m_haze->show();
    }
#ifdef __EMSCRIPTEN__
    // Each WASM canvas is a QScreen, so resizing the canvas changes the screen
    // geometry without moving the dialog. Without this, shrinking the canvas
    // can leave the dialog out of sight while it still blocks the sketcher.
    connect(screen(), &QScreen::availableGeometryChanged, this,
            &ModalDialog::moveOntoScreen, Qt::UniqueConnection);
    // The canvas may also have shrunk while a reused dialog was hidden
    moveOntoScreen();
#endif
}

void ModalDialog::hideEvent(QHideEvent* event)
{
    if (m_haze != nullptr) {
        m_haze->hide();
    }
    QDialog::hideEvent(event);
}

void ModalDialog::moveOntoScreen()
{
    if (!isVisible()) {
        // Moving a hidden dialog would stop QDialog from re-centering it the
        // next time it's shown
        return;
    }
    const auto frame = frameGeometry();
    const auto pos =
        clamp_position_to_bounds(frame, screen()->availableGeometry());
    if (pos != frame.topLeft()) {
        // For a window, move() positions the frame, not the contents
        move(pos);
    }
}

void ModalDialog::onWindowTitleChanged(const QString& newTitle)
{
    if (m_title_bar != nullptr) {
        m_title_bar->m_title_label->setText(newTitle);
    }
}

void connect_input_widgets_to_timer(const QWidget* const dialog,
                                    const QTimer* const timer)
{
    QList<QObject*> descendents = dialog->children();
    while (!descendents.isEmpty()) {
        auto* child = descendents.takeFirst();
        if (auto* combo = qobject_cast<QComboBox*>(child)) {
            dialog->connect(combo, &QComboBox::currentIndexChanged, timer,
                            qOverload<>(&QTimer::start));
        } else if (auto* sb = qobject_cast<QSpinBox*>(child)) {
            dialog->connect(sb, &QSpinBox::valueChanged, timer,
                            qOverload<>(&QTimer::start));
        } else if (auto* sb = qobject_cast<QDoubleSpinBox*>(child)) {
            dialog->connect(sb, &QDoubleSpinBox::valueChanged, timer,
                            qOverload<>(&QTimer::start));
        } else if (auto* rb = qobject_cast<QRadioButton*>(child)) {
            dialog->connect(rb, &QRadioButton::toggled, timer,
                            qOverload<>(&QTimer::start));
        } else if (auto* cb = qobject_cast<QCheckBox*>(child)) {
#if QT_VERSION >= QT_VERSION_CHECK(6, 7, 0)
            dialog->connect(cb, &QCheckBox::checkStateChanged, timer,
                            qOverload<>(&QTimer::start));
#else
            dialog->connect(cb, &QCheckBox::stateChanged, timer,
                            qOverload<>(&QTimer::start));
#endif
        } else if (auto* le = qobject_cast<QLineEdit*>(child)) {
            dialog->connect(le, &QLineEdit::textChanged, timer,
                            qOverload<>(&QTimer::start));
        } else {
            descendents.append(child->children());
        }
    }
}

} // namespace sketcher
} // namespace schrodinger

#include "schrodinger/sketcher/dialog/modal_dialog.moc"
