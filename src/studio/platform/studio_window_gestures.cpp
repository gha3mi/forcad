#include <QtGui/QImage>
#include <QtGui/QWindow>
#include <QtWidgets/QApplication>
#include <QtWidgets/QWidget>

extern "C" int studio_window_drag_distance()
{
    return QApplication::startDragDistance();
}

extern "C" bool studio_start_window_gesture(QWidget *widget, int horizontal, int vertical)
{
    QWindow *window = widget->windowHandle();
    if (!window)
        return false;
    Qt::Edges edges;
    if (horizontal < 0) edges |= Qt::LeftEdge;
    if (horizontal > 0) edges |= Qt::RightEdge;
    if (vertical < 0) edges |= Qt::TopEdge;
    if (vertical > 0) edges |= Qt::BottomEdge;
    return edges ? window->startSystemResize(edges) : window->startSystemMove();
}

extern "C" void *studio_image_argb32_pixels(QImage *image, int *stride)
{
    if (image->format() != QImage::Format_ARGB32_Premultiplied)
        return nullptr;
    *stride = image->bytesPerLine() / sizeof(QRgb);
    return image->bits();
}
