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

void IVP_Hull_Manager::increase_hull_by_x(IVP_Time t_now, IVP_FLOAT delta_time, IVP_FLOAT gradient_, IVP_FLOAT center_gradient_)
{
    IVP_FLOAT dt = t_now - last_vpsi_time;
    IVP_Eval fp;
    hull_value_last_vpsi = fp.store_float(fp(hull_value_last_vpsi) + fp(gradient) * fp(dt));
    hull_center_value_last_vpsi = fp.store_float(fp(hull_center_value_last_vpsi) + fp(center_gradient) * fp(dt));
    last_vpsi_time = t_now;
    gradient = fp.store_float(fp(gradient_) * fp(IVP_HULL_MANAGER_GRADIENT_FACTOR));
    center_gradient = center_gradient_;

    hull_value_next_psi = fp.store_float(fp(hull_value_last_vpsi) + fp(delta_time) * fp(gradient));
    IVP_ASSERT(hull_value_next_psi >= 0.0f);
}

#endif // IVP_HULL_MANAGER_MACROS_INCLUDED