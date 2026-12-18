#include "schrodinger/sketcher/widget/scaled_picture_label.h"

#include <QEvent>
#include <QPixmap>
#include <QResizeEvent>

#include "schrodinger/sketcher/widget/widget_utils.h"

namespace schrodinger
{
namespace sketcher
{

ScaledPictureLabel::ScaledPictureLabel(QWidget* parent) : QLabel(parent)
{
    setAlignment(Qt::AlignCenter);
}

void ScaledPictureLabel::setPicture(const QPicture& picture)
{
    m_picture = picture;
    updatePixmap();
}

void ScaledPictureLabel::clearPicture()
{
    setPicture(QPicture());
}

bool ScaledPictureLabel::hasPicture() const
{
    return !m_picture.isNull();
}

void ScaledPictureLabel::setSizeHint(const QSize& size)
{
    m_size_hint = size;
    updateGeometry();
}

QSize ScaledPictureLabel::sizeHint() const
{
    return m_size_hint;
}

QSize ScaledPictureLabel::minimumSizeHint() const
{
    return QSize(0, 0);
}

void ScaledPictureLabel::resizeEvent(QResizeEvent* event)
{
    QLabel::resizeEvent(event);
    updatePixmap();
}

bool ScaledPictureLabel::event(QEvent* event)
{
    if (event->type() == QEvent::DevicePixelRatioChange) {
        updatePixmap();
    }
    return QLabel::event(event);
}

void ScaledPictureLabel::updatePixmap()
{
    const auto target_size = contentsRect().size();
    setPixmap(
        render_picture_to_pixmap(m_picture, target_size, devicePixelRatioF()));
}

} // namespace sketcher
} // namespace schrodinger

#include "schrodinger/sketcher/widget/scaled_picture_label.moc"
