#define BOOST_TEST_MODULE test_scaled_picture_label
#include <boost/test/unit_test.hpp>

#include <QImage>
#include <QPainter>
#include <QPicture>
#include <QPixmap>
#include <QRect>
#include <QSize>

#include "../test_common.h"
#include "schrodinger/sketcher/widget/scaled_picture_label.h"

BOOST_GLOBAL_FIXTURE(QApplicationRequiredFixture);

std::ostream& operator<<(std::ostream& os, const QSize& size)
{
    return os << "QSize(" << size.width() << ", " << size.height() << ")";
}

std::ostream& operator<<(std::ostream& os, const QRect& rect)
{
    return os << "QRect(" << rect.x() << ", " << rect.y() << ", "
              << rect.width() << ", " << rect.height() << ")";
}

namespace schrodinger
{
namespace sketcher
{

/**
 * @return A picture of the given size that is entirely filled
 */
static QPicture make_filled_picture(const QSize& size)
{
    QPicture picture;
    const QRect rect(QPoint(0, 0), size);
    picture.setBoundingRect(rect);
    QPainter painter(&picture);
    painter.fillRect(rect, Qt::red);
    return picture;
}

/**
 * @return The part of the label's pixmap that was painted, in the label's
 * coordinates
 */
static QRect get_painted_rect(const ScaledPictureLabel& label)
{
    const auto pixmap = label.pixmap();
    BOOST_REQUIRE(!pixmap.isNull());
    const auto image = pixmap.toImage();
    QRect painted;
    for (int y = 0; y < image.height(); ++y) {
        for (int x = 0; x < image.width(); ++x) {
            if (image.pixelColor(x, y).alpha() > 128) {
                painted |= QRect(x, y, 1, 1);
            }
        }
    }
    const qreal ratio = pixmap.devicePixelRatio();
    return QRect(
        QPoint(qRound(painted.x() / ratio), qRound(painted.y() / ratio)),
        QSize(qRound(painted.width() / ratio),
              qRound(painted.height() / ratio)));
}

/**
 * The size hint is whatever was set, regardless of the picture, and the label
 * can shrink to nothing
 */
BOOST_AUTO_TEST_CASE(size_hints)
{
    ScaledPictureLabel label;
    label.setSizeHint(QSize(240, 200));
    BOOST_TEST(label.sizeHint() == QSize(240, 200));
    BOOST_TEST(label.minimumSizeHint() == QSize(0, 0));
    label.setPicture(make_filled_picture(QSize(1000, 50)));
    BOOST_TEST(label.sizeHint() == QSize(240, 200));
    BOOST_TEST(label.minimumSizeHint() == QSize(0, 0));
}

/**
 * The picture is scaled to fit the label, preserving its aspect ratio, and
 * centered, including after the label is resized
 */
BOOST_AUTO_TEST_CASE(scaling)
{
    ScaledPictureLabel label;
    label.resize(400, 400);
    label.show();

    label.setPicture(make_filled_picture(QSize(200, 100)));
    BOOST_TEST(label.hasPicture());
    BOOST_TEST(label.pixmap().deviceIndependentSize().toSize() ==
               QSize(400, 400));
    BOOST_TEST(get_painted_rect(label) == QRect(0, 100, 400, 200));

    label.setPicture(make_filled_picture(QSize(100, 200)));
    BOOST_TEST(get_painted_rect(label) == QRect(100, 0, 200, 400));

    label.setPicture(make_filled_picture(QSize(200, 100)));
    label.resize(200, 400);
    BOOST_TEST(label.pixmap().deviceIndependentSize().toSize() ==
               QSize(200, 400));
    BOOST_TEST(get_painted_rect(label) == QRect(0, 150, 200, 100));
}

/**
 * Clearing the picture, or setting a null one, leaves the label empty
 */
BOOST_AUTO_TEST_CASE(clearing)
{
    ScaledPictureLabel label;
    label.resize(100, 100);
    label.show();
    BOOST_TEST(!label.hasPicture());
    BOOST_TEST(label.pixmap().isNull());

    label.setPicture(make_filled_picture(QSize(10, 10)));
    BOOST_TEST(!label.pixmap().isNull());
    label.clearPicture();
    BOOST_TEST(!label.hasPicture());
    BOOST_TEST(label.pixmap().isNull());

    label.setPicture(make_filled_picture(QSize(10, 10)));
    label.setPicture(QPicture());
    BOOST_TEST(!label.hasPicture());
    BOOST_TEST(label.pixmap().isNull());
}

} // namespace sketcher
} // namespace schrodinger
