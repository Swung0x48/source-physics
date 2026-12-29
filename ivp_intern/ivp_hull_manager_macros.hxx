// Copyright (C) Ipion Software GmbH 1999-2000. All rights reserved.

#ifndef IVP_HULL_MANAGER_MACROS_INCLUDED
#define IVP_HULL_MANAGER_MACROS_INCLUDED

IVP_BOOL IVP_Hull_Manager::are_events_in_hull()
{
    if (sorted_synapses.find_min_value() - hull_value_next_psi < 0.0f)
    { // no other synapses need to be checked
        return IVP_TRUE;
    }
    else
    {
        return IVP_FALSE;
    }
}

void IVP_Hull_Manager::check_hull_synapses(IVP_Environment *pEnv)
{
    // check all synapses

    // eventually throw hull limit exceeded event
    IVP_FLOAT syn_val;
    int maxcnt = get_synapse_check_count(pEnv);
    while ((syn_val = sorted_synapses.find_min_value() - hull_value_next_psi) < 0.0f)
    { // no other synapses need to be checked
        // syn hull event is to be fired
        IVP_Listener_Hull *syn = (IVP_Listener_Hull *)sorted_synapses.find_min_elem(); // corresponding synapse
        syn->hull_limit_exceeded_event(this, syn_val);                                 // ATT: syn MUST update/remove itself/its peer from min_hash!
        if (maxcnt-- < 0)
            break;
    }
}

struct IVP_Hull_Advance
{
    IVP_Hull_Times times;
    IVP_FLOAT next_gradient;
    IVP_FLOAT step;

    template <class Eval>
    void operator()(Eval &fp, IVP_FLOAT *out) const
    {
        out[0] = times.current(fp);
        out[1] = fp.store_float(fp(times.center) + fp(times.center_gradient) * fp(times.elapsed));
        out[2] = fp.store_float(fp(next_gradient) * fp(IVP_HULL_MANAGER_GRADIENT_FACTOR));
        out[3] = fp.store_float(fp(out[0]) + fp(step) * fp(out[2]));
    }
};

void IVP_Hull_Manager::increase_hull_by_x(IVP_Time t_now, IVP_FLOAT delta_time, IVP_FLOAT gradient_, IVP_FLOAT center_gradient_)
{
    IVP_FLOAT dt = t_now - last_vpsi_time;
    const IVP_Hull_Advance advance = {
        {hull_value_last_vpsi, hull_center_value_last_vpsi, gradient, center_gradient, dt}, gradient_, delta_time};
    IVP_FLOAT values[4];
    ivp_evaluate_floats<4>("hull advance", advance, values);
    last_vpsi_time = t_now;
    hull_value_last_vpsi = values[0];
    hull_center_value_last_vpsi = values[1];
    gradient = values[2];
    center_gradient = center_gradient_;
    hull_value_next_psi = values[3];
    IVP_ASSERT(hull_value_next_psi >= 0.0f);
}

#endif // IVP_HULL_MANAGER_MACROS_INCLUDED