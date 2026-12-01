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
