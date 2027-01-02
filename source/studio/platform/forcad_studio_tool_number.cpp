#include <QtWidgets/QDoubleSpinBox>

// qt-fortran 0.2.0 changes the accepted input syntax when textFromValue
// is connected. Keep Qt's native parser for exact modeling fields.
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
