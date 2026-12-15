#pragma once

#include <QLabel>
#include <QPicture>
#include <QSize>

#include "schrodinger/sketcher/definitions.h"

class QEvent;
class QResizeEvent;

namespace schrodinger
{
namespace sketcher
{

/**
 * A label that shows a picture scaled to fit inside the label, preserving the
 * picture's aspect ratio, and centered.
 *
 * The picture is rasterized into the label's pixmap at the label's size and
 * device pixel ratio, so it stays sharp as the label is resized. The label's
 * size hint doesn't depend on the picture, so showing or clearing a picture
 * never resizes the label's window.
 */
class SKETCHER_API ScaledPictureLabel : public QLabel
{
    Q_OBJECT
  public:
    ScaledPictureLabel(QWidget* parent = nullptr);

    /**
     * Show the given picture. A null picture clears the label.
     */
    void setPicture(const QPicture& picture);

    /**
     * Clear the picture, leaving the label empty
     */
    void clearPicture();

    /**
     * @return Whether the label is showing a picture
     */
    bool hasPicture() const;

    /**
     * Set the size that the label should be when there's room, which is
     * independent of the picture
     */
    void setSizeHint(const QSize& size);

    /**
     * Overridden QLabel method: the size set with setSizeHint()
     */
    QSize sizeHint() const override;

    /**
     * Overridden QLabel method: the label can shrink to its minimum size, so
     * the picture never forces the window to grow
     */
    QSize minimumSizeHint() const override;

  protected:
    /**
     * Overridden QLabel method: rasterize the picture at the new size
     */
    void resizeEvent(QResizeEvent* event) override;

    /**
     * Overridden QLabel method: rasterize the picture again when the device
     * pixel ratio changes
     */
    bool event(QEvent* event) override;

  private:
    /**
     * Rasterize the picture into the label's pixmap at the label's current
     * size and device pixel ratio
     */
    void updatePixmap();

    QPicture m_picture;
    QSize m_size_hint;
};

} // namespace sketcher
} // namespace schrodinger
