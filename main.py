# ------------------------------------------------------------------
# MAIN
# ------------------------------------------------------------------

summary = []

# UCSC
try:

    ucsc_lifted, ucsc_unmapped = run_ucsc()

    summary.append(
        analyse_tool(
            "UCSC LiftOver",
            ucsc_lifted,
            ucsc_unmapped
        )
    )

except Exception as e:

    summary.append({
        "Tool": "UCSC LiftOver",
        "Error": str(e)
    })


# CrossMap
try:

    crossmap_output = run_crossmap()

    summary.append(
        analyse_tool(
            "CrossMap",
            crossmap_output
        )
    )

except Exception as e:

    summary.append({
        "Tool": "CrossMap",
        "Error": str(e)
    })


# segment_liftover
try:

    segment_output = run_segment_liftover()

    summary.append({
        "Tool": "segment_liftover",
        "Output Directory": str(segment_output)
    })

except Exception as e:

    summary.append({
        "Tool": "segment_liftover",
        "Error": str(e)
    })


# ------------------------------------------------------------------
# RESULTS
# ------------------------------------------------------------------

results_df = pd.DataFrame(summary)

print("\nLIFTOVER COMPARISON\n")
print(results_df)

results_df.to_csv(
    OUTDIR / "liftover_comparison.csv",
    index=False
)