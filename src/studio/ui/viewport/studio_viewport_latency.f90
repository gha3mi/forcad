! Opt-in, bounded timing of application-side camera paint milestones.
module studio_viewport_latency
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: iso_c_binding, only: c_double
    implicit none(type,external)
    private
    public :: viewport_latency_t,latency_statistics_t,latency_drag,latency_wheel
    public :: start_latency,stop_latency,cancel_latency_input,begin_latency_input,end_latency_input,observe_latency_paint
    public :: record_latency_input,record_latency_release,record_latency_paint,latency_statistics

    integer,parameter :: latency_drag=1,latency_wheel=2,capacity=64
    type :: latency_series_t
        real(c_double) :: ms(capacity)=0.0_c_double
        integer :: count=0,next=1
    end type latency_series_t
    type :: viewport_latency_t
        logical :: enabled=.false.
        integer :: input=0
        integer(int64) :: rate=0_int64,first_tick=0_int64,last_tick=0_int64
        integer(int64) :: view_version=0_int64,painted_version=-1_int64
        logical :: first_pending=.false.,settle_pending=.false.
        type(latency_series_t) :: response,settle
    end type viewport_latency_t
    type :: latency_statistics_t
        integer :: count=0
        real(c_double) :: p50=0.0_c_double,p95=0.0_c_double
    end type latency_statistics_t
contains

    subroutine start_latency(state)
        type(viewport_latency_t),intent(out) :: state
        call system_clock(count_rate=state%rate)
        state%enabled=state%rate>0_int64
    end subroutine start_latency

    pure subroutine stop_latency(state)
        type(viewport_latency_t),intent(inout) :: state
        state%enabled=.false.
        call cancel_latency_input(state)
    end subroutine stop_latency

    pure subroutine cancel_latency_input(state)
        type(viewport_latency_t),intent(inout) :: state
        state%input=0
        state%first_pending=.false.
        state%settle_pending=.false.
    end subroutine cancel_latency_input

    subroutine begin_latency_input(state,mode)
        type(viewport_latency_t),intent(inout) :: state
        integer,intent(in) :: mode
        integer(int64) :: tick

        if(.not.state%enabled)return
        if(mode==latency_drag.and.state%input==mode.and..not.state%settle_pending)then
            call advance_latency_view(state)
            return
        end if
        call system_clock(tick)
        call record_latency_input(state,mode,tick)
    end subroutine begin_latency_input

    subroutine end_latency_input(state,mode)
        type(viewport_latency_t),intent(inout) :: state
        integer,intent(in) :: mode
        integer(int64) :: tick

        if(.not.state%enabled.or.state%input/=mode)return
        tick=state%last_tick
        if(mode==latency_drag)call system_clock(tick)
        call record_latency_release(state,mode,tick)
    end subroutine end_latency_input

    subroutine observe_latency_paint(state,scene_painted,settled_scene)
        type(viewport_latency_t),intent(inout) :: state
        logical,intent(in) :: scene_painted,settled_scene
        integer(int64) :: tick

        if(.not.state%enabled)return
        if(scene_painted)state%painted_version=state%view_version
        if(.not.(scene_painted.and.state%first_pending).and..not.latency_settle_ready(state,settled_scene))return
        call system_clock(tick)
        call record_latency_paint(state,tick,scene_painted,settled_scene)
    end subroutine observe_latency_paint

    pure subroutine record_latency_input(state,mode,tick)
        type(viewport_latency_t),intent(inout) :: state
        integer,intent(in) :: mode
        integer(int64),intent(in) :: tick

        if(.not.state%enabled.or.state%rate<=0_int64.or.tick<0_int64)return
        if(mode/=latency_drag.and.mode/=latency_wheel)return
        call advance_latency_view(state)
        if(state%input/=mode.or.state%settle_pending)then
            state%first_tick=tick
            state%first_pending=.true.
            state%settle_pending=.false.
        end if
        state%input=mode
        state%last_tick=tick
    end subroutine record_latency_input

    pure subroutine record_latency_release(state,mode,tick)
        type(viewport_latency_t),intent(inout) :: state
        integer,intent(in) :: mode
        integer(int64),intent(in) :: tick

        if(.not.state%enabled.or.state%input/=mode.or.tick<state%last_tick)return
        state%last_tick=tick
        state%settle_pending=.true.
    end subroutine record_latency_release

    pure subroutine record_latency_paint(state,tick,scene_painted,settled_scene)
        type(viewport_latency_t),intent(inout) :: state
        integer(int64),intent(in) :: tick
        logical,intent(in) :: scene_painted,settled_scene

        if(.not.state%enabled.or.state%rate<=0_int64)return
        if(tick<state%first_tick.or.tick<state%last_tick)then
            call cancel_latency_input(state)
            return
        end if
        if(scene_painted)state%painted_version=state%view_version
        if(scene_painted.and.state%first_pending)then
            call keep_sample(state%response,tick-state%first_tick,state%rate)
            state%first_pending=.false.
        end if
        if(latency_settle_ready(state,settled_scene))then
            call keep_sample(state%settle,tick-state%last_tick,state%rate)
            call cancel_latency_input(state)
        end if
    end subroutine record_latency_paint

    pure subroutine advance_latency_view(state)
        type(viewport_latency_t),intent(inout) :: state

        if(state%view_version==huge(state%view_version))then
            state%view_version=0_int64
            state%painted_version=-1_int64
        end if
        state%view_version=state%view_version+1_int64
    end subroutine advance_latency_view

    pure logical function latency_settle_ready(state,normal_frame) result(ready)
        type(viewport_latency_t),intent(in) :: state
        logical,intent(in) :: normal_frame

        ready=normal_frame.and.state%settle_pending.and.state%view_version==state%painted_version
    end function latency_settle_ready

    pure subroutine keep_sample(series,ticks,rate)
        type(latency_series_t),intent(inout) :: series
        integer(int64),intent(in) :: ticks,rate

        series%ms(series%next)=1000.0_c_double*real(ticks,c_double)/real(rate,c_double)
        series%count=min(series%count+1,capacity)
        series%next=mod(series%next,capacity)+1
    end subroutine keep_sample

    pure function latency_statistics(state,settled) result(stats)
        type(viewport_latency_t),intent(in) :: state
        logical,intent(in) :: settled
        type(latency_statistics_t) :: stats

        if(settled)then
            stats=summarize(state%settle)
        else
            stats=summarize(state%response)
        end if
    end function latency_statistics

    pure function summarize(series) result(stats)
        type(latency_series_t),intent(in) :: series
        type(latency_statistics_t) :: stats
        real(c_double) :: ordered(capacity),value
        integer :: i,j,n

        n=series%count
        stats%count=n
        if(n==0)return
        ordered(:n)=series%ms(:n)
        do i=2,n
            value=ordered(i)
            j=i-1
            do while(j>=1)
                if(ordered(j)<=value)exit
                ordered(j+1)=ordered(j)
                j=j-1
            end do
            ordered(j+1)=value
        end do
        stats%p50=ordered((n+1)/2)
        stats%p95=ordered((95*n+99)/100)
    end function summarize
end module studio_viewport_latency
