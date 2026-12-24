#include <QtGui/QImage>
#include <QtGui/QWindow>
#include <QtWidgets/QApplication>
#include <QtWidgets/QDoubleSpinBox>
#include <QtWidgets/QLineEdit>
#include <QtWidgets/QTableWidget>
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

// qt-fortran does not expose persistent table editors or indexWidget.
extern "C" QLineEdit *studio_table_editor(QTableWidget *table, int row, int column)
{
    return qobject_cast<QLineEdit *>(table->cellWidget(row, column));
}

extern "C" void studio_persistent_editor(QTableWidget *table, int row, int column, int open)
{
    auto *item = table->item(row, column);
    if (!item)
        return;
    if (open != 0) {
        table->openPersistentEditor(item);
    } else {
        // Qt can defer deletion until the next event loop iteration.
        if (auto *editor = table->cellWidget(row, column))
            editor->setObjectName(QString());
        table->closePersistentEditor(item);
    }
}

// Keep the spin box precision and native editing, but omit insignificant
// trailing zeros when Qt formats the value for a compact tool field.
class StudioToolNumber final : public QDoubleSpinBox
{
public:
    using QDoubleSpinBox::QDoubleSpinBox;

protected:
    QString textFromValue(double value) const override
    {
        QString text = QDoubleSpinBox::textFromValue(value);
        const auto point = locale().decimalPoint();
        if (text.contains(point)) {
            const auto zero = locale().zeroDigit();
            while (text.endsWith(zero))
                text.chop(zero.size());
            if (text.endsWith(point))
                text.chop(point.size());
        }
        return text;
    }
};

extern "C" QDoubleSpinBox *studio_tool_number(QWidget *parent)
{
    return new StudioToolNumber(parent);
}
