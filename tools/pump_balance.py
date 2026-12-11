"""수렴한 단계별 항을 같은 시각, 같은 온도장으로 다시 읽어 4개 경로를 각각 검산한다."""

SAMPLES = (
    0,
    0.5,
    10,
    20,
    30,
    37.5,
    40,
    42,
    45,
    48,
    51,
    60,
    62.5,
    90,
    98.5,
    120,
    180,
    300,
    425.5,
    600,
    900,
)


def balance(a, b, z, hx, x, t, dt):
    # 과도에서는 emit/step으로 직전 상태를 덮기 전에 호출해야 관성항이 보존된다.
    c = a.c
    h, l = x[0] + x[2], x[1] + x[3]
    mz = c.hot_flow(h, l) * c.z_ratio
    dz, z_loss, z_B, z_I, em = z.path(mz, t, dt)
    dx, x_loss, x_B, x_I = hx.path(mz * c.hx_ratio, dt)
    for i in range(2):
        terms = {}
        ph, pl, head, rpm, mp = a.branch(x, i, t, dt, terms)
        for j, link in enumerate(("HP", "LP")):
            d2, loss2, B2, I2 = b.path(j, (h, l)[j], dt)
            p1 = (ph, pl)[j]
            need = d2 + dz + dx
            pipe_loss = terms["feed_loss"] + terms["loss"][j]
            pipe_I = terms["feed_I"] + terms["inertia"][j]
            buoy = B2 + z_B + x_B
            friction = pipe_loss + loss2 + z_loss + x_loss
            inertia = pipe_I + I2 + z_I + x_I
            error = head + em + buoy - friction - inertia
            if abs(error) > 1.0e-4 or abs(p1 - need) > 1.0e-4:
                raise ArithmeticError((c.test, t, i, j, error, p1 - need))
            yield {
                "case": c.test,
                "time_s": t,
                "pump": i + 1,
                "path": link,
                "pump_rpm": rpm,
                "pump_kg_s": mp,
                "branch_kg_s": x[2 * i + j],
                "header_kg_s": (h, l)[j],
                "lower_total_kg_s": h + l,
                "z_kg_s": mz,
                "ihx_kg_s": mz * c.hx_ratio,
                "pump_net_Pa": head,
                "em_Pa": em,
                "buoy_total_Pa": buoy,
                "flow_loss_Pa": friction,
                "inertia_total_Pa": inertia,
                "residual_Pa": error,
                "p1_available_Pa": p1,
                "p234_required_Pa": need,
                "net2_Pa": d2,
                "net3_Pa": dz,
                "net4_Pa": dx,
                "feed_loss_Pa": terms["feed_loss"],
                "pipe_loss_Pa": terms["loss"][j],
                "inertia1_Pa": pipe_I,
                "loss2_Pa": loss2,
                "buoy2_Pa": B2,
                "inertia2_Pa": I2,
                "loss3_Pa": z_loss,
                "buoy3_Pa": z_B,
                "inertia3_Pa": z_I,
                "loss4_Pa": x_loss,
                "buoy4_Pa": x_B,
                "inertia4_Pa": x_I,
            }


def iterations(test, t, trace):
    for k, (x, r) in enumerate(trace):
        yield {
            "case": test,
            "time_s": t,
            "iteration": k,
            "h1_kg_s": x[0],
            "l1_kg_s": x[1],
            "h2_kg_s": x[2],
            "l2_kg_s": x[3],
            "R1H_Pa": r[0],
            "R1L_Pa": r[1],
            "R2H_Pa": r[2],
            "R2L_Pa": r[3],
            "max_abs_Pa": max(map(abs, r)),
        }
