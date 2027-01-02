module forcad_studio_signals
    use qt_core, only: QtfSignal, QSignal, qt_slot
    implicit none(type, external)
    private
    public :: connect_notification

contains

    subroutine connect_notification(signal, slot, data)
        class(QtfSignal), intent(in) :: signal
        procedure(qt_slot) :: slot
        class(*), target, intent(inout) :: data
        type(QSignal) :: notification

        notification = QSignal(signal%sender, signal%id, signal%serial)
        call notification%connect(slot, data)
    end subroutine connect_notification

end module forcad_studio_signals
